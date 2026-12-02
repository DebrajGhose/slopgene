//! SlopGene scripting: a Rhai engine in which sequence documents are ordinary values.
//!
//! Scripts open files, inspect and edit documents, run analyses and save results. The same
//! engine runs from the command line (`slopgene run script.rhai`) and inside the desktop app.
//! Positions are 1-based and inclusive, as everywhere else in SlopGene.
//!
//! ```rhai
//! for path in glob("plasmids/**/*.dna") {
//!     let doc = open(path);
//!     let cuts = doc.cut_counts("EcoRI,BamHI");
//!     print(`${doc.name}\t${doc.length} bp\tEcoRI x${cuts.EcoRI}`);
//! }
//! ```

mod api;
pub mod files;

pub use api::{API, ApiEntry, api_json, api_text};

use rhai::{Array, Dynamic, Engine, EvalAltResult, Map, Scope};
use slopgene_core::codon::{self, CodonChoice, CodonTable, OptimizeOptions, ReverseMode};
use slopgene_core::digest::{circularize, digest, ligate};
use slopgene_core::enzymes::{Enzyme, EnzymeDb, Methylase, cut_counts_in, find_sites_in};
use slopgene_core::io::{self, Format};
use slopgene_core::mutagenesis::{self, MutagenesisOptions};
use slopgene_core::primer_design::{Candidate, DEFAULT_TARGET_TM, DesignOptions};
use slopgene_core::primers::{self, BindingRules, TmConditions};
use slopgene_core::protocol::{self, Change, NewFile, Orientation, Protocol, Run};
use slopgene_core::render::bench::{BenchOptions, render_bench};
use slopgene_core::render::{self, ApproxMeasure, MapOptions, Theme};
use slopgene_core::search::{find_dna, find_protein};
use slopgene_core::translate::{GeneticCode, OrfOptions, find_orfs, translate, translate_feature};
use slopgene_core::*;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

type R<T> = std::result::Result<T, Box<EvalAltResult>>;

/// A sequence document inside a script, with the file it came from (if any).
#[derive(Clone, Debug)]
pub struct Doc {
    pub doc: Document,
    pub path: Option<PathBuf>,
}

fn err<T>(message: impl std::fmt::Display) -> R<T> {
    Err(message.to_string().into())
}

fn core<T>(result: slopgene_core::Result<T>) -> R<T> {
    result.map_err(|e| e.to_string().into())
}

fn to_dyn(value: serde_json::Value) -> Dynamic {
    rhai::serde::to_dynamic(value).unwrap_or(Dynamic::UNIT)
}

fn usize_of(n: i64, what: &str) -> R<usize> {
    usize::try_from(n).map_err(|_| format!("{what} must not be negative (got {n})").into())
}

/// A 1-based inclusive range on the document.
fn span_of(doc: &Document, start: i64, end: i64) -> R<Span> {
    core(Span::from_1based(usize_of(start, "start")?, usize_of(end, "end")?, doc.len(), doc.is_circular()))
}

fn db() -> &'static EnzymeDb {
    EnzymeDb::builtin()
}

/// Enzymes from a set name or a comma-separated list.
fn enzymes_from(spec: &str) -> R<Vec<&'static Enzyme>> {
    core(db().set(spec))
}

fn feature_dyn(f: &Feature, seq_len: usize, index: usize) -> Dynamic {
    let mut v = json::feature_to_value(f, seq_len);
    v["index"] = serde_json::json!(index + 1);
    to_dyn(v)
}

/// Find a feature by exact name (case-insensitive) or `#N`.
fn find_feature<'a>(doc: &'a Document, name: &str) -> R<(usize, &'a Feature)> {
    if let Some(n) = name.strip_prefix('#').and_then(|n| n.parse::<usize>().ok()) {
        return match doc.features.get(n.wrapping_sub(1)) {
            Some(f) => Ok((n - 1, f)),
            None => err(format!("there is no feature #{n}")),
        };
    }
    let mut found = doc.features.iter().enumerate().filter(|(_, f)| f.name.eq_ignore_ascii_case(name));
    match (found.next(), found.next()) {
        (Some(hit), None) => Ok(hit),
        (None, _) => err(format!("no feature named '{name}'")),
        (Some(_), Some(_)) => err(format!("several features are named '{name}'; use \"#N\"")),
    }
}

/// A new DNA document as a script makes it: methylated as DNA from E. coli is, which is what
/// SnapGene assumes of a new file too. `doc.methylation = "none"` says otherwise.
fn fresh_dna(name: &str, seq: Vec<u8>, topology: Topology) -> Document {
    let mut doc = Document::new_dna(name, seq, topology);
    doc.methylation = Methylation::E_COLI;
    doc
}

fn clean(bases: &str) -> R<Vec<u8>> {
    alphabet::clean_nucleotides(bases).map(|b| b.to_ascii_uppercase()).map_err(|e| e.into())
}

/// Print one line to standard output. When the reader has gone away (for example `| head`),
/// exit quietly instead of failing, as command-line tools are expected to.
pub fn stdout_line(text: &str) {
    use std::io::Write;
    let mut out = std::io::stdout().lock();
    if writeln!(out, "{text}").and_then(|_| out.flush()).is_err() {
        std::process::exit(0);
    }
}

/// Options for running a script.
#[derive(Clone, Default)]
pub struct RunOptions {
    /// Values passed to the script as the `ARGS` map.
    pub args: Vec<(String, String)>,
    /// Where `print` output goes. `None` prints to standard output.
    pub output: Option<Arc<Mutex<String>>>,
    /// A document made available to the script as `DOC` (the desktop app passes the open file).
    pub document: Option<Doc>,
}

/// Build an engine with the whole SlopGene API registered.
pub fn engine(output: Option<Arc<Mutex<String>>>) -> Engine {
    let mut engine = Engine::new();
    engine.set_max_expr_depths(256, 256);
    if output.is_none() {
        engine.on_print(stdout_line);
    }
    if let Some(buffer) = output.clone() {
        engine.on_print(move |text| {
            if let Ok(mut b) = buffer.lock() {
                b.push_str(text);
                b.push('\n');
            }
        });
        let debug_buffer = output;
        engine.on_debug(move |text, _, _| {
            if let Some(b) = &debug_buffer
                && let Ok(mut b) = b.lock()
            {
                b.push_str(text);
                b.push('\n');
            }
        });
    }
    register_documents(&mut engine);
    register_analysis(&mut engine);
    register_utilities(&mut engine);
    register_protocols(&mut engine);
    files::register(&mut engine);
    engine
}

/// Run a script. Returns the value of its last expression.
pub fn run(source: &str, options: RunOptions) -> std::result::Result<Dynamic, String> {
    let engine = engine(options.output.clone());
    let mut scope = Scope::new();
    let mut args = Map::new();
    for (k, v) in &options.args {
        args.insert(k.as_str().into(), v.clone().into());
    }
    scope.push_constant("ARGS", args);
    if let Some(doc) = options.document {
        scope.push("DOC", doc);
    }
    engine.eval_with_scope::<Dynamic>(&mut scope, source).map_err(|e| e.to_string())
}

/// Run a script with `DOC` bound to a document, and return the script's result together with
/// `DOC` as the script left it (the desktop app applies those changes to the open file).
pub fn run_with_document(source: &str, options: RunOptions) -> (std::result::Result<Dynamic, String>, Option<Doc>) {
    let engine = engine(options.output.clone());
    let mut scope = Scope::new();
    let mut args = Map::new();
    for (k, v) in &options.args {
        args.insert(k.as_str().into(), v.clone().into());
    }
    scope.push_constant("ARGS", args);
    if let Some(doc) = options.document {
        scope.push("DOC", doc);
    }
    let result = engine.eval_with_scope::<Dynamic>(&mut scope, source).map_err(|e| e.to_string());
    let doc = scope.get_value::<Doc>("DOC");
    (result, doc)
}

/// A script value as JSON (documents become SlopGene document JSON).
pub fn to_json_value(value: &Dynamic) -> serde_json::Value {
    if let Some(doc) = value.clone().try_cast::<Doc>() {
        return json::document_to_value(&doc.doc, false);
    }
    rhai::serde::from_dynamic::<serde_json::Value>(value).unwrap_or_else(|_| serde_json::Value::String(value.to_string()))
}

fn register_documents(engine: &mut Engine) {
    engine.register_type_with_name::<Doc>("Doc");

    // Opening and creating.
    engine.register_fn("open", |path: &str| -> R<Doc> {
        let doc = core(io::read_one(path))?;
        Ok(Doc { doc, path: Some(PathBuf::from(path)) })
    });
    engine.register_fn("open_all", |path: &str| -> R<Array> {
        let docs = core(io::read_path(path))?;
        Ok(docs.into_iter().map(|doc| Dynamic::from(Doc { doc, path: Some(PathBuf::from(path)) })).collect())
    });
    engine.register_fn("fetch", |accession: &str| -> R<Doc> { fetch_record(accession, &Map::new()) });
    engine.register_fn("fetch", |accession: &str, options: Map| -> R<Doc> { fetch_record(accession, &options) });
    engine.register_fn("new_dna", |name: &str, seq: &str| -> R<Doc> { Ok(Doc { doc: fresh_dna(name, clean(seq)?, Topology::Linear), path: None }) });
    engine.register_fn("new_dna", |name: &str, seq: &str, topology: &str| -> R<Doc> {
        let t = Topology::parse(topology).ok_or("topology must be linear or circular")?;
        Ok(Doc { doc: fresh_dna(name, clean(seq)?, t), path: None })
    });
    engine.register_fn("from_json", |text: &str| -> R<Doc> {
        let value: serde_json::Value = serde_json::from_str(text).map_err(|e| e.to_string())?;
        Ok(Doc { doc: core(json::document_from_value(&value))?, path: None })
    });

    // Properties.
    engine.register_get("name", |d: &mut Doc| d.doc.name.clone());
    engine.register_set("name", |d: &mut Doc, v: &str| d.doc.name = v.to_string());
    engine.register_get("description", |d: &mut Doc| d.doc.meta.description.clone());
    engine.register_set("description", |d: &mut Doc, v: &str| d.doc.meta.description = v.to_string());
    engine.register_get("length", |d: &mut Doc| d.doc.len() as i64);
    engine.register_fn("len", |d: &mut Doc| d.doc.len() as i64);
    engine.register_get("seq", |d: &mut Doc| d.doc.seq_str());
    engine.register_get("topology", |d: &mut Doc| d.doc.topology.name().to_string());
    engine.register_get("methylation", |d: &mut Doc| d.doc.methylation.describe());
    engine.register_get("molecule", |d: &mut Doc| d.doc.molecule.name().to_string());
    engine.register_get("is_circular", |d: &mut Doc| d.doc.is_circular());
    engine.register_get("gc", |d: &mut Doc| alphabet::gc_fraction(&d.doc.seq) * 100.0);
    engine.register_get("path", |d: &mut Doc| d.path.as_ref().map(|p| p.to_string_lossy().replace('\\', "/")).unwrap_or_default());
    engine.register_get("features", |d: &mut Doc| -> Array {
        let n = d.doc.len();
        d.doc.features.iter().enumerate().map(|(ii, f)| feature_dyn(f, n, ii)).collect()
    });
    engine.register_get("primers", |d: &mut Doc| -> Array {
        let n = d.doc.len();
        d.doc.primers.iter().map(|p| to_dyn(json::primer_to_value(p, n))).collect()
    });
    // A read's qualities: the stretch they keep, and the qualities themselves as FASTQ writes
    // them. A document without qualities has neither.
    engine.register_get("trimmed", |d: &mut Doc| -> Dynamic {
        match d.doc.trace.as_ref().filter(|t| t.has_quality(d.doc.len())) {
            Some(_) => {
                let span = d.doc.usable();
                let (a, b) = span.to_1based(d.doc.len());
                to_dyn(serde_json::json!({ "start": a, "end": b, "length": span.len() }))
            }
            None => Dynamic::UNIT,
        }
    });
    engine.register_get("quality", |d: &mut Doc| -> String {
        d.doc.trace.as_ref().filter(|t| t.has_quality(d.doc.len())).map(|t| t.quality.iter().map(|&q| (q.min(93) + 33) as char).collect()).unwrap_or_default()
    });
    engine.register_fn("to_string", |d: &mut Doc| format!("Doc({}, {} bp, {})", d.doc.name, d.doc.len(), d.doc.topology.name()));
    engine.register_fn("to_debug", |d: &mut Doc| format!("Doc({}, {} bp, {})", d.doc.name, d.doc.len(), d.doc.topology.name()));
    engine.register_fn("to_map", |d: &mut Doc| to_dyn(json::document_to_value(&d.doc, true)));
    engine.register_fn("to_json", |d: &mut Doc| serde_json::to_string_pretty(&json::document_to_value(&d.doc, true)).unwrap_or_default());
    engine.register_fn("copy", |d: &mut Doc| d.clone());

    // Reading parts.
    engine.register_fn("subseq", |d: &mut Doc, start: i64, end: i64| -> R<String> {
        Ok(String::from_utf8_lossy(&d.doc.subseq(span_of(&d.doc, start, end)?)).into_owned())
    });
    engine.register_fn("feature", |d: &mut Doc, name: &str| -> R<Dynamic> {
        let (index, f) = find_feature(&d.doc, name)?;
        Ok(feature_dyn(f, d.doc.len(), index))
    });
    engine.register_fn("has_feature", |d: &mut Doc, name: &str| d.doc.features.iter().any(|f| f.name.eq_ignore_ascii_case(name)));
    engine.register_fn("features_of_type", |d: &mut Doc, kind: &str| -> Array {
        let n = d.doc.len();
        d.doc.features.iter().enumerate().filter(|(_, f)| f.kind.eq_ignore_ascii_case(kind)).map(|(ii, f)| feature_dyn(f, n, ii)).collect()
    });
    engine.register_fn("feature_seq", |d: &mut Doc, name: &str| -> R<String> {
        let (_, f) = find_feature(&d.doc, name)?;
        Ok(String::from_utf8_lossy(&f.extract(&d.doc.seq)).into_owned())
    });
    engine.register_fn("translate_feature", |d: &mut Doc, name: &str| -> R<String> {
        let (_, f) = find_feature(&d.doc, name)?;
        Ok(String::from_utf8_lossy(&translate_feature(f, &d.doc)).into_owned())
    });
    engine.register_fn("extract", |d: &mut Doc, start: i64, end: i64| -> R<Doc> {
        let span = span_of(&d.doc, start, end)?;
        Ok(Doc { doc: core(edit::extract(&d.doc, span))?, path: None })
    });

    // Editing in place. Primer binding sites are recomputed after sequence changes.
    let rules = BindingRules::default();
    engine.register_fn("insert", move |d: &mut Doc, pos: i64, bases: &str| -> R<()> {
        let pos = usize_of(pos, "position")?;
        if pos == 0 || pos > d.doc.len() + 1 {
            return err(format!("insert position must be 1..={} (the new bases start there)", d.doc.len() + 1));
        }
        core(edit::insert(&mut d.doc, pos - 1, &clean(bases)?))?;
        primers::refresh_binding_sites(&mut d.doc, &rules);
        Ok(())
    });
    engine.register_fn("delete", move |d: &mut Doc, start: i64, end: i64| -> R<()> {
        let span = span_of(&d.doc, start, end)?;
        core(edit::delete(&mut d.doc, span))?;
        primers::refresh_binding_sites(&mut d.doc, &rules);
        Ok(())
    });
    engine.register_fn("replace", move |d: &mut Doc, start: i64, end: i64, bases: &str| -> R<()> {
        let span = span_of(&d.doc, start, end)?;
        core(edit::replace(&mut d.doc, span, &clean(bases)?))?;
        primers::refresh_binding_sites(&mut d.doc, &rules);
        Ok(())
    });
    engine.register_fn("reverse_complement", |d: &mut Doc| edit::reverse_complement(&mut d.doc));
    engine.register_fn("invert", move |d: &mut Doc, start: i64, end: i64| -> R<()> {
        let span = span_of(&d.doc, start, end)?;
        core(edit::invert_region(&mut d.doc, span))?;
        primers::refresh_binding_sites(&mut d.doc, &rules);
        Ok(())
    });
    engine.register_fn("set_origin", |d: &mut Doc, pos: i64| -> R<()> {
        let pos = usize_of(pos, "position")?;
        if pos == 0 {
            return err("positions start at 1");
        }
        core(edit::set_origin(&mut d.doc, pos - 1))
    });
    engine.register_set("topology", |d: &mut Doc, t: &str| -> R<()> {
        let t = Topology::parse(t).ok_or("topology must be linear or circular")?;
        edit::set_topology(&mut d.doc, t);
        Ok(())
    });
    engine.register_set("methylation", |d: &mut Doc, state: &str| -> R<()> {
        match d.doc.methylation.changed(state) {
            Ok(methylation) => {
                d.doc.methylation = methylation;
                Ok(())
            }
            Err(e) => err(e),
        }
    });
    engine.register_fn("add_feature", |d: &mut Doc, name: &str, kind: &str, start: i64, end: i64, strand: &str| -> R<Dynamic> {
        let span = span_of(&d.doc, start, end)?;
        let strand = Strand::parse(strand).ok_or("strand must be forward, reverse, both or none")?;
        let feature = Feature::new(name, kind, span, strand);
        d.doc.features.push(feature);
        let index = d.doc.features.len() - 1;
        Ok(feature_dyn(&d.doc.features[index], d.doc.len(), index))
    });
    engine.register_fn("add_feature", |d: &mut Doc, spec: Map| -> R<Dynamic> {
        let get = |k: &str| spec.get(k).map(|v| v.to_string());
        let name = get("name").ok_or("add_feature needs a name")?;
        let kind = get("type").unwrap_or_else(|| "misc_feature".into());
        let start = spec.get("start").and_then(|v| v.as_int().ok()).ok_or("add_feature needs start")?;
        let end = spec.get("end").and_then(|v| v.as_int().ok()).ok_or("add_feature needs end")?;
        let strand = Strand::parse(&get("strand").unwrap_or_else(|| "forward".into())).ok_or("bad strand")?;
        let mut feature = Feature::new(name, kind, span_of(&d.doc, start, end)?, strand);
        if let Some(color) = get("color").and_then(|c| Color::parse_hex(&c)) {
            feature.set_color(Some(color));
        }
        if let Some(quals) = spec.get("qualifiers").and_then(|q| q.read_lock::<Map>().map(|m| m.clone())) {
            for (k, v) in quals {
                feature.set_qualifier(k.as_str(), QualValue::Text(v.to_string()));
            }
        }
        d.doc.features.push(feature);
        let index = d.doc.features.len() - 1;
        Ok(feature_dyn(&d.doc.features[index], d.doc.len(), index))
    });
    engine.register_fn("remove_feature", |d: &mut Doc, name: &str| -> i64 {
        let before = d.doc.features.len();
        d.doc.features.retain(|f| !f.name.eq_ignore_ascii_case(name));
        (before - d.doc.features.len()) as i64
    });
    engine.register_fn("update_feature", |d: &mut Doc, name: &str, changes: Map| -> R<()> {
        let (index, _) = find_feature(&d.doc, name)?;
        let seq_len = d.doc.len();
        let circular = d.doc.is_circular();
        let feature = &mut d.doc.features[index];
        for (key, value) in changes {
            match key.as_str() {
                "name" => feature.name = value.to_string(),
                "type" => feature.kind = value.to_string(),
                "strand" => feature.strand = Strand::parse(&value.to_string()).ok_or("bad strand")?,
                "color" => feature.set_color(Some(Color::parse_hex(&value.to_string()).ok_or("colour must be #rrggbb")?)),
                "range" => {
                    let span = core(slopgene_core::span::parse_range(&value.to_string(), seq_len, circular))?;
                    let color = feature.color();
                    feature.segments = vec![Segment::new(span)];
                    feature.set_color(color);
                }
                other => feature.set_qualifier(other, QualValue::Text(value.to_string())),
            }
        }
        Ok(())
    });
    engine.register_fn("add_primer", move |d: &mut Doc, name: &str, seq: &str| -> R<Dynamic> {
        let bases = clean(seq)?;
        d.doc.primers.push(Primer::new(name, String::from_utf8_lossy(&bases).into_owned()));
        primers::refresh_binding_sites(&mut d.doc, &rules);
        let p = d.doc.primers.last().unwrap();
        Ok(to_dyn(json::primer_to_value(p, d.doc.len())))
    });
    engine.register_fn("remove_primer", |d: &mut Doc, name: &str| -> i64 {
        let before = d.doc.primers.len();
        d.doc.primers.retain(|p| !p.name.eq_ignore_ascii_case(name));
        (before - d.doc.primers.len()) as i64
    });
    engine.register_fn("refresh_primers", move |d: &mut Doc| primers::refresh_binding_sites(&mut d.doc, &rules));

    // Saving. The format follows the extension; `save()` writes back to the file it came from.
    engine.register_fn("save", |d: &mut Doc| -> R<String> {
        let path = d.path.clone().ok_or("this document has no file yet; use save(path)")?;
        // Writing back must not drop what the file's format cannot hold, such as features added
        // to a FASTA file. Saving under a new name in another format is an explicit choice.
        let format = io::format_of(&path);
        let lost = io::losses(&d.doc, format);
        if !lost.is_empty() {
            let keep = path.with_extension(Format::SnapGene.extension(d.doc.molecule));
            return err(format!(
                "{} is a {} file, which cannot keep {}; nothing was written. Use save(\"{}\") to keep everything",
                path.display(),
                format.name(),
                lost.join(", "),
                keep.to_string_lossy().replace('\\', "/")
            ));
        }
        d.doc.meta.modified = Some(clock::today_iso());
        core(io::write_path(&d.doc, &path, None))?;
        Ok(path.to_string_lossy().into_owned())
    });
    engine.register_fn("save", |d: &mut Doc, path: &str| -> R<String> {
        d.doc.meta.modified = Some(clock::today_iso());
        core(io::write_path(&d.doc, path, None))?;
        d.path = Some(PathBuf::from(path));
        Ok(path.to_string())
    });
    engine.register_fn("save", |d: &mut Doc, path: &str, format: &str| -> R<String> {
        let format = Format::from_name(format).ok_or("format must be dna, genbank, fasta or json")?;
        d.doc.meta.modified = Some(clock::today_iso());
        core(io::write_path(&d.doc, path, Some(format)))?;
        Ok(path.to_string())
    });
    engine.register_fn("render", |d: &mut Doc, path: &str| -> R<String> { render_to(&d.doc, path, Map::new()) });
    engine.register_fn("render", |d: &mut Doc, path: &str, options: Map| -> R<String> { render_to(&d.doc, path, options) });
    engine.register_fn("chromatogram", |d: &mut Doc, path: &str| -> R<String> { chromatogram_to(&d.doc, path, Map::new()) });
    engine.register_fn("chromatogram", |d: &mut Doc, path: &str, options: Map| -> R<String> { chromatogram_to(&d.doc, path, options) });
}

/// Draw a sequencing read's chromatogram to SVG or PNG. Options: width, trace_height,
/// bases_per_row, dark, quality (the bars over the bases), trimmed (only the bases quality
/// trimming keeps).
fn chromatogram_to(doc: &Document, path: &str, options: Map) -> R<String> {
    use slopgene_core::render::chromatogram::{ChromatogramOptions, render as draw};
    let num = |k: &str, default: f32| {
        options.get(k).and_then(|v| v.as_float().ok().map(|f| f as f32).or_else(|| v.as_int().ok().map(|i| i as f32))).unwrap_or(default)
    };
    let flag = |k: &str, default: bool| options.get(k).and_then(|v| v.as_bool().ok()).unwrap_or(default);
    if !doc.molecule.is_nucleic() {
        return Err(format!("{} is not DNA, so it has no chromatogram", doc.name).into());
    }
    // Only the stretch quality trimming keeps, when asked for and when it kept anything.
    let span = flag("trimmed", false).then(|| doc.usable()).filter(|s| !s.is_empty());
    let dark = flag("dark", false);
    let chrom = ChromatogramOptions {
        width: num("width", 1000.0),
        trace_height: num("trace_height", 90.0),
        theme: if dark { Theme::dark() } else { Theme::light() },
        bases_per_row: num("bases_per_row", 60.0).max(10.0) as usize,
        show_quality: flag("quality", true),
        span,
        ..ChromatogramOptions::default()
    };
    let scene = draw(doc, &chrom);
    files::save_scene(&scene, std::path::Path::new(path), 2.0).map_err(|e| e.to_string())?;
    Ok(path.to_string())
}

/// The guide RNAs a nuclease could use. Options: nuclease, feature or start and end to cut
/// inside, max_mismatches, and against (documents to look for other sites in).
fn crispr_of(d: &mut Doc, options: &Map) -> R<Array> {
    use slopgene_core::crispr::{self, GuideOptions};
    let name = options.get("nuclease").map(|v| v.to_string()).unwrap_or_else(|| "SpCas9".into());
    let nuclease = crispr::nuclease(&name).ok_or_else(|| format!("no nuclease called {name}"))?;
    // The stretch to cut inside: a feature by name, or a 1-based range.
    let within = match options.get("feature").map(|v| v.to_string()) {
        Some(feature) => Some(core(slopgene_core::protocol::locate(&d.doc, &feature))?),
        None => match (options.get("start"), options.get("end")) {
            (Some(a), Some(b)) => Some(span_of(&d.doc, a.as_int().map_err(|_| "start must be a number")?, b.as_int().map_err(|_| "end must be a number")?)?),
            _ => None,
        },
    };
    let settings = GuideOptions { nuclease, within, max_mismatches: options.get("max_mismatches").and_then(|v| v.as_int().ok()).unwrap_or(3).max(0) as usize };
    let mut guides = core(crispr::guides(&d.doc, &settings))?;
    // The document itself is always searched for other places a guide could cut.
    let others: Vec<Doc> = match options.get("against").and_then(|v| v.clone().try_cast::<Array>()) {
        Some(list) => list.into_iter().filter_map(|v| v.try_cast::<Doc>()).collect(),
        None => Vec::new(),
    };
    let mut searched: Vec<&Document> = vec![&d.doc];
    searched.extend(others.iter().map(|o| &o.doc));
    crispr::off_targets(&mut guides, &searched, &settings);
    let len = d.doc.len();
    Ok(guides
        .iter()
        .map(|g| {
            let (start, end) = g.span.to_1based(len.max(1));
            to_dyn(serde_json::json!({
                "spacer": g.text(),
                "pam": String::from_utf8_lossy(&g.pam),
                "start": start,
                "end": end,
                "strand": if g.strand == slopgene_core::Strand::Reverse { "reverse" } else { "forward" },
                "cut": g.cut.0,
                "gc_percent": (g.gc * 1000.0).round() / 10.0,
                "in_features": g.in_features,
                "off_targets": g.off_targets.len(),
                "exact_off_targets": g.exact_off_targets(),
                "warnings": g.warnings,
            }))
        })
        .collect())
}

/// Lay overlapping reads over one another and return the contigs they make. Options:
/// min_overlap, min_identity, trim, name.
fn contigs_of(reads: Array, options: &Map) -> R<Dynamic> {
    use slopgene_core::assemble::{self, AssembleOptions};
    let docs: Vec<Document> = reads
        .into_iter()
        .map(|r| r.try_cast::<Doc>().map(|d| d.doc).ok_or_else(|| "contigs takes a list of documents".into()))
        .collect::<R<Vec<Document>>>()?;
    let number = |k: &str, default: f64| options.get(k).and_then(|v| v.as_float().ok().or_else(|| v.as_int().ok().map(|i| i as f64))).unwrap_or(default);
    let settings = AssembleOptions {
        min_overlap: number("min_overlap", 25.0).max(0.0) as usize,
        min_identity: number("min_identity", 0.9),
        trim: options.get("trim").and_then(|v| v.as_bool().ok()).unwrap_or(true),
        name: options.get("name").map(|v| v.to_string()).unwrap_or_default(),
        close_circles: options.get("circular").and_then(|v| v.as_bool().ok()).unwrap_or(false),
    };
    let made = core(assemble::assemble(&docs, &settings))?;
    // Each contig with the consensus as a document, so a script can save or align it.
    let contigs: Vec<Dynamic> = made
        .contigs
        .iter()
        .map(|c| {
            let len = c.doc.len();
            let reads: Vec<serde_json::Value> = c
                .reads
                .iter()
                .map(|r| {
                    let (start, end) = r.span.to_1based(len.max(1));
                    serde_json::json!({ "name": r.name, "start": start, "end": end, "reverse": r.reverse, "identity": (r.identity * 1000.0).round() / 1000.0, "dropped": r.dropped })
                })
                .collect();
            let disagreements: Vec<serde_json::Value> =
                c.disagreements.iter().map(|d| serde_json::json!({ "position": d.at + 1, "consensus": (d.consensus as char).to_string(), "description": d.describe() })).collect();
            let mut map = Map::new();
            map.insert("contig".into(), Dynamic::from(Doc { doc: c.doc.clone(), path: None }));
            map.insert("length".into(), Dynamic::from(len as i64));
            map.insert("circular".into(), Dynamic::from(c.doc.is_circular()));
            map.insert("circular_overlap".into(), c.circular_overlap.map_or(Dynamic::UNIT, |o| Dynamic::from(o as i64)));
            map.insert("reads".into(), to_dyn(serde_json::Value::Array(reads)));
            map.insert("disagreements".into(), to_dyn(serde_json::Value::Array(disagreements)));
            map.insert("read_more_than_once".into(), Dynamic::from(c.overlapped() as i64));
            map.insert("summary".into(), Dynamic::from(c.summary()));
            Dynamic::from(map)
        })
        .collect();
    let mut out = Map::new();
    out.insert("contigs".into(), Dynamic::from(contigs));
    out.insert("unplaced".into(), Dynamic::from(made.unplaced.into_iter().map(Dynamic::from).collect::<Array>()));
    Ok(Dynamic::from(out))
}

/// Draw a map to SVG or PNG. Options: width, height, enzymes (set or list, "none"), dark,
/// colors ("palette" or "file") and gc (true plots the GC content along the map).
fn render_to(doc: &Document, path: &str, options: Map) -> R<String> {
    let num = |k: &str, default: f32| {
        options.get(k).and_then(|v| v.as_float().ok().map(|f| f as f32).or_else(|| v.as_int().ok().map(|i| i as f32))).unwrap_or(default)
    };
    let enzymes = options.get("enzymes").map(|v| v.to_string()).unwrap_or_else(|| "common".into());
    let marks = if enzymes.eq_ignore_ascii_case("none") { Vec::new() } else { render::unique_cutter_marks(doc, &enzymes_from(&enzymes)?) };
    let dark = options.get("dark").and_then(|v| v.as_bool().ok()).unwrap_or(false);
    let colors = options.get("colors").and_then(|v| render::ColorMode::parse(&v.to_string())).unwrap_or_default();
    let map_options = MapOptions {
        width: num("width", 900.0),
        height: num("height", 700.0),
        theme: if dark { Theme::dark() } else { Theme::light() },
        enzymes: marks,
        colors,
        gc_plot: options.get("gc").and_then(|v| v.as_bool().ok()).unwrap_or(false),
        ..MapOptions::default()
    };
    let scene = render::render_map(doc, &map_options, &ApproxMeasure);
    files::save_scene(&scene, std::path::Path::new(path), 2.0).map_err(|e| e.to_string())?;
    Ok(path.to_string())
}

fn register_analysis(engine: &mut Engine) {
    engine.register_fn("sites", |d: &mut Doc, spec: &str| -> R<Array> {
        let enzymes = enzymes_from(spec)?;
        let n = d.doc.len();
        Ok(find_sites_in(&d.doc, &enzymes)
            .into_iter()
            .filter(|s| !s.cuts.is_empty())
            .map(|s| {
                let (a, b) = Span::new(s.start, s.start + s.len).to_1based(n);
                to_dyn(serde_json::json!({ "enzyme": s.enzyme, "start": a, "end": b, "strand": s.strand.name(), "cut": s.cuts[0].pos.max(1) }))
            })
            .collect())
    });
    engine.register_fn("cut_counts", |d: &mut Doc, spec: &str| -> R<Map> {
        let enzymes = enzymes_from(spec)?;
        let mut out = Map::new();
        for (e, n) in cut_counts_in(&d.doc, &enzymes) {
            out.insert(e.name.as_str().into(), (n as i64).into());
        }
        Ok(out)
    });
    engine.register_fn("blocked_sites", |d: &mut Doc, spec: &str| -> R<Array> {
        let enzymes = enzymes_from(spec)?;
        let n = d.doc.len();
        Ok(find_sites_in(&d.doc, &enzymes)
            .into_iter()
            .filter_map(|s| s.blocked.map(|block| (s, block)))
            .map(|(s, block)| {
                let (a, b) = Span::new(s.start, s.start + s.len).to_1based(n);
                let cut = s.blocked_cuts.first().map_or(a, |c| c.pos.max(1));
                to_dyn(serde_json::json!({
                    "enzyme": s.enzyme, "start": a, "end": b, "strand": s.strand.name(), "cut": cut,
                    "blocked_by": block.methylase.name(), "reason": block.describe(),
                }))
            })
            .collect())
    });
    engine.register_fn("unique_cutters", |d: &mut Doc, spec: &str| -> R<Array> {
        let marks = render::unique_cutter_marks(&d.doc, &enzymes_from(spec)?);
        Ok(marks.into_iter().map(|m| to_dyn(serde_json::json!({ "enzyme": m.name, "cut": m.pos.max(1) }))).collect())
    });
    engine.register_fn("digest", |d: &mut Doc, spec: &str| -> R<Array> {
        let enzymes = enzymes_from(spec)?;
        let result = core(digest(&d.doc, &enzymes))?;
        let n = d.doc.len();
        Ok(result
            .fragments
            .into_iter()
            .map(|f| {
                let (a, b) = f.span.to_1based(n);
                let mut m = Map::new();
                m.insert("length".into(), (f.doc.len() as i64).into());
                m.insert("start".into(), (a as i64).into());
                m.insert("end".into(), (b as i64).into());
                m.insert("left_enzyme".into(), f.left_enzyme.clone().map(Dynamic::from).unwrap_or(Dynamic::UNIT));
                m.insert("right_enzyme".into(), f.right_enzyme.clone().map(Dynamic::from).unwrap_or(Dynamic::UNIT));
                m.insert("left_end".into(), f.doc.ends.left.describe().into());
                m.insert("right_end".into(), f.doc.ends.right.describe().into());
                m.insert("doc".into(), Dynamic::from(Doc { doc: f.doc, path: None }));
                Dynamic::from_map(m)
            })
            .collect())
    });
    engine.register_fn("nearest_cuts", |d: &mut Doc, start: i64, end: i64, spec: &str| -> R<Dynamic> { nearest_cuts_of(d, start, end, spec, Map::new()) });
    engine.register_fn("nearest_cuts", |d: &mut Doc, start: i64, end: i64, spec: &str, options: Map| -> R<Dynamic> {
        nearest_cuts_of(d, start, end, spec, options)
    });
    engine.register_fn("excision", |d: &mut Doc, start: i64, end: i64, left: &str, right: &str| -> R<Dynamic> {
        excision_of(d, start, end, left, right, Map::new())
    });
    engine.register_fn("excision", |d: &mut Doc, start: i64, end: i64, left: &str, right: &str, options: Map| -> R<Dynamic> {
        excision_of(d, start, end, left, right, options)
    });
    engine.register_fn("gc_windows", |d: &mut Doc, window: i64, step: i64| -> R<Array> {
        let (window, step) = (usize_of(window, "window")?, usize_of(step, "step")?);
        if window == 0 || step == 0 {
            return err("window and step must be at least 1");
        }
        let len = d.doc.len();
        let mut windows = Array::new();
        let mut start = 0;
        while start < len {
            let end = if d.doc.is_circular() { start + window } else { (start + window).min(len) };
            let span = Span::new(start, end).normalize(len);
            let (a, b) = span.to_1based(len);
            let gc = alphabet::gc_fraction(&d.doc.subseq(span)) * 100.0;
            windows.push(to_dyn(serde_json::json!({ "start": a, "end": b, "gc": gc })));
            start += step;
        }
        Ok(windows)
    });
    engine.register_fn("orfs", |d: &mut Doc| -> Array { orfs_of(&d.doc, 75) });
    engine.register_fn("orfs", |d: &mut Doc, min_codons: i64| -> R<Array> { Ok(orfs_of(&d.doc, usize_of(min_codons, "min_codons")?)) });
    engine.register_fn("find", |d: &mut Doc, pattern: &str| -> R<Array> { find_in(&d.doc, pattern, 0) });
    engine.register_fn("find", |d: &mut Doc, pattern: &str, mismatches: i64| -> R<Array> { find_in(&d.doc, pattern, usize_of(mismatches, "mismatches")?) });
    engine.register_fn("find_protein", |d: &mut Doc, motif: &str| -> R<Array> {
        let motif = alphabet::clean_protein(motif).map_err(|e| e.to_string())?;
        let n = d.doc.len();
        Ok(find_protein(&d.doc.seq, d.doc.is_circular(), &motif, GeneticCode::standard())
            .into_iter()
            .map(|h| {
                let (a, b) = h.span.to_1based(n);
                to_dyn(serde_json::json!({ "start": a, "end": b, "strand": h.strand.name() }))
            })
            .collect())
    });
    engine.register_fn("pcr", |d: &mut Doc, fwd: &str, rev: &str| -> R<Doc> {
        let pick = |text: &str, name: &str| -> R<Primer> {
            if let Some(p) = d.doc.primers.iter().find(|p| p.name.eq_ignore_ascii_case(text)) {
                return Ok(p.clone());
            }
            Ok(Primer::new(name, String::from_utf8_lossy(&clean(text)?).into_owned()))
        };
        let product = core(slopgene_core::pcr::pcr(&d.doc, &pick(fwd, "forward")?, &pick(rev, "reverse")?, &BindingRules::default()))?;
        Ok(Doc { doc: product.doc, path: None })
    });
    engine.register_fn("ligate", |a: Doc, b: Doc| -> R<Doc> { Ok(Doc { doc: core(ligate(&a.doc, &b.doc))?, path: None }) });
    engine.register_fn("restriction_clone", |vector: Doc, insert: Doc, spec: &str| -> R<Array> {
        let products = core(slopgene_core::cloning::restriction_clone(&vector.doc, &insert.doc, &enzymes_from(spec)?))?;
        Ok(products.into_iter().map(|p| Dynamic::from(Doc { doc: p.doc, path: None })).collect())
    });
    engine.register_fn("assemble", |fragments: Array| -> R<Doc> { assemble_docs(fragments, 15, true) });
    engine.register_fn("assemble", |fragments: Array, min_overlap: i64| -> R<Doc> { assemble_docs(fragments, usize_of(min_overlap, "min_overlap")?, true) });
    engine.register_fn("golden_gate", |parts: Array, enzyme_name: &str| -> R<Doc> {
        let enzyme = db().get(enzyme_name).ok_or_else(|| format!("unknown enzyme '{enzyme_name}'"))?;
        let docs = docs_of(parts)?;
        Ok(Doc { doc: core(slopgene_core::cloning::golden_gate(&docs, enzyme))?.doc, path: None })
    });
    engine.register_fn("annotate", |d: &mut Doc, library: Array| -> R<Array> { annotate_with(d, library, 95.0) });
    engine.register_fn("annotate", |d: &mut Doc, library: Array, min_identity: f64| -> R<Array> { annotate_with(d, library, min_identity) });
    engine.register_fn("align", |reference: Doc, read: Doc| -> R<Dynamic> {
        // A trace or FASTQ read aligns by the stretch its qualities keep.
        let usable = read.doc.usable();
        let bases = read.doc.subseq(usable);
        let aln = slopgene_core::align::align_read(&reference.doc, &bases, read.doc.is_circular()).ok_or("the read does not align (no shared 15-mers)")?;
        let mut value = aln.to_json();
        if bases.len() < read.doc.len() {
            let (a, b) = usable.to_1based(read.doc.len());
            value["read_trimmed"] = serde_json::json!({ "start": a, "end": b, "kept": bases.len(), "of": read.doc.len() });
        }
        Ok(to_dyn(value))
    });
    engine.register_fn("circularize", |a: Doc| -> R<Doc> { Ok(Doc { doc: core(circularize(&a.doc))?, path: None }) });
    engine.register_fn("crispr", |d: &mut Doc| -> R<Array> { crispr_of(d, &Map::new()) });
    engine.register_fn("crispr", |d: &mut Doc, options: Map| -> R<Array> { crispr_of(d, &options) });
    engine.register_fn("contigs", |reads: Array| -> R<Dynamic> { contigs_of(reads, &Map::new()) });
    engine.register_fn("contigs", |reads: Array, options: Map| -> R<Dynamic> { contigs_of(reads, &options) });

    // Site-directed mutagenesis, and the codon tools.
    engine.register_fn("mutagenesis", |d: &mut Doc, start: i64, end: i64, to: &str| -> R<Dynamic> {
        let span = span_of(&d.doc, start, end)?;
        mutagenesis_of(d, span, to, &Map::new())
    });
    engine.register_fn("mutagenesis", |d: &mut Doc, start: i64, end: i64, to: &str, options: Map| -> R<Dynamic> {
        let span = span_of(&d.doc, start, end)?;
        mutagenesis_of(d, span, to, &options)
    });
    engine.register_fn("mutagenesis_insert", |d: &mut Doc, after: i64, to: &str| -> R<Dynamic> { mutagenesis_insert(d, after, to, &Map::new()) });
    engine.register_fn("mutagenesis_insert", |d: &mut Doc, after: i64, to: &str, options: Map| -> R<Dynamic> { mutagenesis_insert(d, after, to, &options) });
    engine.register_fn("codon_usage", |d: &mut Doc, feature: &str, table: &str| -> R<Dynamic> { codon_usage_of(d, feature, table) });
    engine.register_fn("optimize", |d: &mut Doc, feature: &str, table: &str| -> R<Dynamic> { optimize_feature(d, feature, table, &Map::new()) });
    engine.register_fn("optimize", |d: &mut Doc, feature: &str, table: &str, options: Map| -> R<Dynamic> { optimize_feature(d, feature, table, &options) });
    engine.register_fn("silent_sites", |d: &mut Doc, feature: &str, enzymes: &str| -> R<Array> { silent_sites_of(d, feature, enzymes, 2) });
    engine.register_fn("silent_sites", |d: &mut Doc, feature: &str, enzymes: &str, max_changes: i64| -> R<Array> {
        silent_sites_of(d, feature, enzymes, usize_of(max_changes, "max_changes")?)
    });
}

/// A number in an options map, whether written as a float or an integer.
fn float_option(options: &Map, key: &str) -> Option<f64> {
    options.get(key).and_then(|v| v.as_float().ok().or_else(|| v.as_int().ok().map(|i| i as f64)))
}

fn int_option(options: &Map, key: &str) -> Option<i64> {
    options.get(key).and_then(|v| v.as_int().ok())
}

fn bool_option(options: &Map, key: &str) -> Option<bool> {
    options.get(key).and_then(|v| v.as_bool().ok())
}

/// Site-directed mutagenesis of a span of the document: a map with the change, the product
/// (with the best primers in it) and every pair designed.
fn mutagenesis_of(d: &Doc, span: Span, to: &str, options: &Map) -> R<Dynamic> {
    let tm = float_option(options, "tm").unwrap_or(DEFAULT_TARGET_TM);
    let count = int_option(options, "pairs").unwrap_or(3).max(1) as usize;
    let bases = if to.trim().is_empty() { Vec::new() } else { clean(to)? };
    let opts = MutagenesisOptions { design: DesignOptions { target_tm: tm, count, ..DesignOptions::default() }, ..MutagenesisOptions::default() };
    let m = core(mutagenesis::mutate(&d.doc, span, &bases, &opts))?;
    let candidate = |c: &Candidate| serde_json::json!({ "sequence": c.text(), "length": c.seq.len(), "anneals": c.annealing().len(), "tm": c.tm, "gc_percent": c.gc_percent, "warnings": c.warnings });
    let pairs: Vec<serde_json::Value> = m
        .pairs
        .iter()
        .map(|p| serde_json::json!({ "forward": candidate(&p.forward), "reverse": candidate(&p.reverse), "penalty": p.penalty, "warnings": p.warnings }))
        .collect();
    let n = m.product.primers.len();
    let primer = |p: &Primer| serde_json::json!({ "name": p.name, "sequence": p.seq });
    let mut map = Map::new();
    map.insert("label".into(), m.label.clone().into());
    map.insert("kind".into(), m.change.kind().name().into());
    map.insert("features".into(), to_dyn(serde_json::json!(m.features)));
    map.insert("effects".into(), to_dyn(serde_json::json!(m.effects)));
    map.insert("forward".into(), to_dyn(primer(&m.product.primers[n - 2])));
    map.insert("reverse".into(), to_dyn(primer(&m.product.primers[n - 1])));
    map.insert("pairs".into(), to_dyn(serde_json::Value::Array(pairs)));
    map.insert("product".into(), Dynamic::from(Doc { doc: m.product, path: None }));
    Ok(Dynamic::from_map(map))
}

/// Mutagenesis that puts new bases after base `after` (1-based).
fn mutagenesis_insert(d: &Doc, after: i64, to: &str, options: &Map) -> R<Dynamic> {
    let at = usize_of(after, "after")?;
    if at > d.doc.len() {
        return err(format!("after must be at most {} (the last base)", d.doc.len()));
    }
    mutagenesis_of(d, Span::new(at, at), to, options)
}

/// The codon usage table a name picks, or an error that lists the tables.
fn codon_table_of(name: &str) -> R<&'static CodonTable> {
    codon::table(name).ok_or_else(|| {
        let keys: Vec<&str> = codon::builtin().iter().map(|t| t.key.as_str()).collect();
        format!("no codon usage table for '{name}'; the tables are {}", keys.join(", ")).into()
    })
}

/// A feature's coding sequence read 5'->3' along its strand, with its span, whether it reads on
/// the bottom strand, and its genetic code.
fn coding_of(doc: &Document, name: &str) -> R<(Vec<u8>, Span, bool, &'static GeneticCode)> {
    let (_, f) = find_feature(doc, name)?;
    if f.segments.len() > 1 {
        return err(format!("{} has {} segments; the codon tools work on one stretch of coding sequence", f.name, f.segments.len()));
    }
    let span = f.span(doc.len());
    let reverse = f.strand == Strand::Reverse;
    let mut bases = alphabet::upper(&span.extract(&doc.seq));
    if reverse {
        bases = alphabet::revcomp(&bases);
    }
    if !bases.len().is_multiple_of(3) {
        return err(format!("{} is {} bases, not a whole number of codons", f.name, bases.len()));
    }
    let code = f.qualifier_text("transl_table").and_then(|t| t.trim().parse::<u32>().ok()).and_then(GeneticCode::get).unwrap_or_else(GeneticCode::standard);
    Ok((bases, span, reverse, code))
}

/// How a host reads a feature's codons: CAI, GC content and the rare codons.
fn codon_usage_of(d: &Doc, feature: &str, table: &str) -> R<Dynamic> {
    let (bases, span, reverse, code) = coding_of(&d.doc, feature)?;
    let host = codon_table_of(table)?;
    let seq_len = d.doc.len();
    let rare: Vec<serde_json::Value> = bases
        .as_chunks::<3>()
        .0
        .iter()
        .enumerate()
        .filter_map(|(ii, codon)| {
            let index = codon::codon_index(codon)?;
            let share = host.relative_usage(index, code);
            (share < 0.10).then(|| {
                let top = if reverse { span.end - 3 * (ii + 1) } else { span.start + 3 * ii };
                serde_json::json!({
                    "codon": ii + 1, "bases": codon::codon_name(index), "amino_acid": (code.amino_acids[index] as char).to_string(),
                    "position": top % seq_len + 1, "relative_usage": share,
                })
            })
        })
        .collect();
    Ok(to_dyn(serde_json::json!({
        "codons": bases.len() / 3, "table": host.key, "organism": host.organism, "cai": codon::cai(&bases, host, code),
        "gc_percent": codon::gc_fraction(&bases) * 100.0, "gc3_percent": codon::gc3_fraction(&bases) * 100.0, "rare_codons": rare,
    })))
}

/// Rewrite a feature's codons for a host in place, keeping the protein, and report the change.
fn optimize_feature(d: &mut Doc, feature: &str, table: &str, options: &Map) -> R<Dynamic> {
    let (bases, span, reverse, code) = coding_of(&d.doc, feature)?;
    let host = codon_table_of(table)?;
    let avoid: Vec<String> = match options.get("avoid") {
        Some(v) if v.is_array() => v.clone().into_array().unwrap_or_default().iter().map(|x| x.to_string()).collect(),
        Some(v) => v.to_string().split(',').map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect(),
        None => Vec::new(),
    };
    let defaults = OptimizeOptions::default();
    let gc_range = match (float_option(options, "gc_low"), float_option(options, "gc_high")) {
        (Some(low), Some(high)) => Some((low / 100.0, high / 100.0)),
        _ => defaults.gc_range,
    };
    let opts = OptimizeOptions {
        choice: if bool_option(options, "matched").unwrap_or(false) { CodonChoice::Matched } else { CodonChoice::MostFrequent },
        seed: int_option(options, "seed").unwrap_or(1).max(0) as u64,
        avoid_enzymes: avoid,
        max_run: int_option(options, "max_run").map(|n| n.max(0) as usize).unwrap_or(defaults.max_run),
        gc_range,
        ..defaults
    };
    let result = core(codon::optimize(&bases, host, code, &opts))?;
    let new_top = if reverse { alphabet::revcomp(&result.seq) } else { result.seq.clone() };
    core(edit::replace(&mut d.doc, span, &new_top))?;
    primers::refresh_binding_sites(&mut d.doc, &BindingRules::default());
    Ok(to_dyn(serde_json::json!({
        "codons": bases.len() / 3, "changed": result.changes.len(), "table": host.key, "organism": host.organism,
        "cai_before": result.cai_before, "cai_after": result.cai_after,
        "gc_before": result.gc_before * 100.0, "gc_after": result.gc_after * 100.0,
        "gc3_before": result.gc3_before * 100.0, "gc3_after": result.gc3_after * 100.0,
        "sequence": String::from_utf8_lossy(&result.seq), "unmet": result.unmet,
    })))
}

/// The silent changes that add or remove sites of enzymes inside a feature.
fn silent_sites_of(d: &Doc, feature: &str, spec: &str, max_changes: usize) -> R<Array> {
    let (_, span, reverse, code) = coding_of(&d.doc, feature)?;
    let enzymes = enzymes_from(spec)?;
    let seq_len = d.doc.len();
    let changes = codon::silent_site_changes(&d.doc.seq, d.doc.is_circular(), span, reverse, &enzymes, code, max_changes);
    Ok(changes
        .iter()
        .map(|c| {
            let (a, b) = c.site.to_1based(seq_len);
            let subs: Vec<serde_json::Value> =
                c.subs.iter().map(|s| serde_json::json!({ "position": s.pos + 1, "from": (s.from as char).to_string(), "to": (s.to as char).to_string() })).collect();
            let codons: Vec<serde_json::Value> = c
                .codons
                .iter()
                .map(|e| {
                    serde_json::json!({ "codon": e.codon + 1, "from": String::from_utf8_lossy(&e.old), "to": String::from_utf8_lossy(&e.new), "amino_acid": (e.amino_acid as char).to_string() })
                })
                .collect();
            to_dyn(serde_json::json!({
                "enzyme": c.enzyme, "action": c.kind.name(), "site": { "start": a, "end": b, "strand": c.strand.name() },
                "substitutions": subs, "codons": codons, "side_effects": c.side_effects(),
            }))
        })
        .collect())
}

/// A coding sequence for a protein with a host's codon usage, as `reverse_translate` gives it.
fn reverse_translate_with(protein: &str, table: &str, options: &Map) -> R<String> {
    let residues = alphabet::clean_protein(protein).map_err(|e| -> Box<EvalAltResult> { e.into() })?;
    let host = codon_table_of(table)?;
    let code = GeneticCode::standard();
    let mode = text_option(options, "mode").unwrap_or_else(|| "frequent".to_string());
    let dna = match mode.as_str() {
        "frequent" => codon::reverse_translate(&residues, host, code, ReverseMode::MostFrequent),
        "weighted" => codon::reverse_translate(&residues, host, code, ReverseMode::Weighted { seed: int_option(options, "seed").unwrap_or(1).max(0) as u64 }),
        "degenerate" => codon::degenerate_reverse_translate(&residues, code),
        other => return err(format!("mode must be frequent, weighted or degenerate (got '{other}')")),
    };
    Ok(String::from_utf8_lossy(&dna).into_owned())
}

/// A record from NCBI, whole or the `range` of it (a 1-based range such as "1000..2500"),
/// reverse-complemented when `revcomp` is set.
fn fetch_record(accession: &str, options: &Map) -> R<Doc> {
    let range = match text_option(options, "range") {
        Some(text) => Some(core(ncbi::parse_range(&text))?),
        None => None,
    };
    let request = ncbi::Request { accession: accession.to_string(), range, revcomp: bool_option(options, "revcomp").unwrap_or(false) };
    Ok(Doc { doc: core(ncbi::fetch(&request))?, path: None })
}

/// Add features from a library (an array of file paths or documents) to a document; returns
/// what was added.
fn annotate_with(d: &mut Doc, library: Array, min_identity: f64) -> R<Array> {
    let mut lib = slopgene_core::annotate::FeatureLibrary::new();
    for item in library {
        if let Some(doc) = item.clone().try_cast::<Doc>() {
            lib.add_document(&doc.doc, 30);
        } else {
            for doc in core(io::read_path(item.to_string()))? {
                lib.add_document(&doc, 30);
            }
        }
    }
    let hits = slopgene_core::annotate::annotate(&d.doc, &lib, min_identity / 100.0);
    let len = d.doc.len();
    let mut added = Array::new();
    for hit in hits {
        let index = d.doc.features.len();
        let mut value = json::feature_to_value(&hit.feature, len);
        value["identity"] = serde_json::json!(hit.identity * 100.0);
        value["index"] = serde_json::json!(index + 1);
        added.push(to_dyn(value));
        d.doc.features.push(hit.feature);
    }
    Ok(added)
}

/// Documents from a script array.
fn docs_of(items: Array) -> R<Vec<Document>> {
    items.into_iter().map(|v| v.try_cast::<Doc>().map(|d| d.doc).ok_or_else(|| "expected an array of documents".into())).collect()
}

/// The `vector` option of the cloning functions: the document an insert goes into.
fn vector_option(options: &Map) -> R<Option<Doc>> {
    match options.get("vector") {
        Some(value) => Ok(Some(value.clone().try_cast::<Doc>().ok_or("vector must be a document")?)),
        None => Ok(None),
    }
}

/// The enzymes that cut nearest a region of a document on each side, nearest first (see
/// `slopgene_core::excise`). Options: `vector` (the document the insert goes into, so each
/// enzyme says how often it cuts it) and `count` (how many enzymes on each side).
fn nearest_cuts_of(d: &Doc, start: i64, end: i64, spec: &str, options: Map) -> R<Dynamic> {
    let region = span_of(&d.doc, start, end)?;
    let enzymes = enzymes_from(spec)?;
    let count = match options.get("count") {
        Some(value) => usize_of(value.as_int().map_err(|_| "count must be a number")?, "count")?,
        None => slopgene_core::excise::DEFAULT_PER_SIDE,
    };
    let vector = vector_option(&options)?;
    let found = slopgene_core::excise::nearest_cuts(&d.doc, region, &enzymes, vector.as_ref().map(|v| &v.doc), count);
    Ok(to_dyn(found.to_json()))
}

/// What cutting a document with `left` before a region and `right` after it gives: the piece
/// that holds the region, with its ends. Option: `vector`, on which the pair is checked too.
fn excision_of(d: &Doc, start: i64, end: i64, left: &str, right: &str, options: Map) -> R<Dynamic> {
    let region = span_of(&d.doc, start, end)?;
    let enzyme = |name: &str| db().get(name).ok_or_else(|| -> Box<EvalAltResult> { format!("unknown enzyme '{name}'").into() });
    let vector = vector_option(&options)?;
    let cut = core(slopgene_core::excise::excision(&d.doc, region, enzyme(left)?, enzyme(right)?, vector.as_ref().map(|v| &v.doc)))?;
    Ok(to_dyn(cut.to_json(d.doc.len())))
}

fn assemble_docs(fragments: Array, min_overlap: usize, circular: bool) -> R<Doc> {
    let docs = docs_of(fragments)?;
    Ok(Doc { doc: core(slopgene_core::cloning::homology_assembly(&docs, min_overlap, circular))?.doc, path: None })
}

fn orfs_of(doc: &Document, min_codons: usize) -> Array {
    let n = doc.len();
    let options = OrfOptions { min_codons, ..OrfOptions::default() };
    find_orfs(&doc.seq, doc.is_circular(), &options)
        .into_iter()
        .map(|o| {
            let (a, b) = o.span.to_1based(n);
            to_dyn(serde_json::json!({ "start": a, "end": b, "strand": o.strand.name(), "frame": o.frame, "codons": o.codons }))
        })
        .collect()
}

fn find_in(doc: &Document, pattern: &str, mismatches: usize) -> R<Array> {
    let probe = clean(pattern)?;
    let n = doc.len();
    Ok(find_dna(&doc.seq, doc.is_circular(), &probe, mismatches, true)
        .into_iter()
        .map(|h| {
            let (a, b) = h.span.to_1based(n);
            to_dyn(serde_json::json!({ "start": a, "end": b, "strand": h.strand.name(), "mismatches": h.mismatches }))
        })
        .collect())
}

/// Cloning protocol files: run one, write a new one, and make the changes the app's bench makes.
/// Each returns the run as `slopgene protocol run --json` reports it.
fn register_protocols(engine: &mut Engine) {
    engine.register_fn("protocol_run", |path: &str| -> R<Dynamic> {
        let path = PathBuf::from(path);
        let (plan, ran) = core(protocol::run_file(&path, db()))?;
        Ok(run_value(&path, &plan, &ran, None))
    });
    engine.register_fn("protocol_new", |path: &str, vector: &str, insert: &str| -> R<Dynamic> { protocol_new(path, vector, insert, Map::new()) });
    engine.register_fn("protocol_new", protocol_new);
    engine.register_fn("protocol_add", |path: &str, map: &str| -> R<Dynamic> { protocol_add(path, map, Map::new()) });
    engine.register_fn("protocol_add", protocol_add);
    engine.register_fn("protocol_cut", |path: &str, step: &str, options: Map| -> R<Dynamic> {
        // A part of "" forgets the part, and enzymes of "" take the enzymes off.
        let part = text_option(&options, "part").map(|p| Some(p).filter(|p| !p.trim().is_empty()));
        let enzymes = text_option(&options, "enzymes").map(|e| enzyme_names(&e)).transpose()?;
        change_protocol(path, Change::Cut { step: step.into(), part, enzymes })
    });
    engine.register_fn("protocol_keep", |path: &str, pick: &str, piece: i64| -> R<Dynamic> {
        change_protocol(path, Change::Keep { pick: pick.into(), piece: usize_of(piece, "piece")? })
    });
    engine.register_fn("protocol_put", |path: &str, piece: &str, into: &str| -> R<Dynamic> {
        change_protocol(path, Change::Put { piece: piece.into(), into: into.into(), dephosphorylate: true })
    });
    engine.register_fn("protocol_take_out", |path: &str, piece: &str, join: &str| -> R<Dynamic> {
        change_protocol(path, Change::TakeOut { piece: piece.into(), join: join.into() })
    });
    engine.register_fn("protocol_remove_map", |path: &str, step: &str| -> R<Dynamic> { change_protocol(path, Change::RemoveMap { step: step.into() }) });
    engine.register_fn("protocol_leave_out", |path: &str, step: &str| -> R<Dynamic> { change_protocol(path, Change::LeaveOut { step: step.into() }) });
    engine.register_fn("protocol_dephosphorylate", |path: &str, piece: &str, join: &str| -> R<Dynamic> {
        change_protocol(path, Change::Dephosphorylate { piece: piece.into(), join: join.into() })
    });
    engine.register_fn("protocol_turn", |path: &str, piece: &str, join: &str, way: &str| -> R<Dynamic> {
        let way = Orientation::parse(way).ok_or_else(|| format!("the way is forward, reverse or either (got '{way}')"))?;
        change_protocol(path, Change::Turn { piece: piece.into(), join: join.into(), way })
    });
    engine.register_fn("protocol_copy_out", |path: &str, step: &str| -> R<Dynamic> { change_protocol(path, Change::CopyOut { step: step.into() }) });
    engine.register_fn("protocol_cut_out", |path: &str, step: &str| -> R<Dynamic> { change_protocol(path, Change::CutOut { step: step.into() }) });
    engine.register_fn("protocol_render", |path: &str, out: &str| -> R<Dynamic> { protocol_render(path, out, Map::new()) });
    engine.register_fn("protocol_render", |path: &str, out: &str, options: Map| -> R<Dynamic> { protocol_render(path, out, options) });
    engine.register_fn("protocol_primers", |path: &str, step: &str, options: Map| -> R<Dynamic> {
        // A pair number keeps one of the pairs the run designs, forward and reverse give two
        // primers of one's own, tm aims the design at a melting temperature, and clear designs
        // them anew.
        let pair = match options.get("pair").filter(|v| !v.is_unit()) {
            Some(value) => Some(usize_of(value.as_int().map_err(|_| "pair must be a number")?, "pair")?),
            None => None,
        };
        let (forward, reverse) = (text_option(&options, "forward"), text_option(&options, "reverse"));
        let tm = number_option(&options, "tm")?;
        if pair.is_none() && forward.is_none() && reverse.is_none() && tm.is_none() && !flag_option(&options, "clear") {
            return Err("say what to do with the primers: pair, forward and reverse, tm, or clear: true".into());
        }
        change_protocol(path, Change::Primers { step: step.into(), pair, forward, reverse, tm })
    });
}

/// A protocol's run as a script value: what `slopgene protocol run --json` reports, with the
/// file's path and, after a change, what changed.
fn run_value(path: &Path, plan: &Protocol, ran: &Run, changed: Option<String>) -> Dynamic {
    let mut value = ran.to_json(plan);
    value["path"] = serde_json::json!(path.to_string_lossy().replace('\\', "/"));
    if let Some(changed) = changed {
        value["changed"] = serde_json::json!(changed);
    }
    to_dyn(value)
}

/// Make `change` to the protocol file at `path`, write it back and run it. A change that fails
/// leaves the file alone.
fn change_protocol(path: &str, change: Change) -> R<Dynamic> {
    let path = PathBuf::from(path);
    let (plan, ran, said) = core(protocol::change_file(&path, db(), &change))?;
    Ok(run_value(&path, &plan, &ran, Some(said)))
}

/// Enzyme names from a list such as "EcoRI,BamHI", each checked. "" stands for none.
fn enzyme_names(spec: &str) -> R<Vec<String>> {
    if spec.trim().is_empty() {
        return Ok(Vec::new());
    }
    Ok(enzymes_from(spec)?.iter().map(|e| e.name.clone()).collect())
}

/// Option `key` of an options map as text, when the map has it.
fn text_option(options: &Map, key: &str) -> Option<String> {
    options.get(key).filter(|v| !v.is_unit()).map(|v| v.to_string())
}

/// Option `key` of an options map as a switch, off when the map lacks it.
fn flag_option(options: &Map, key: &str) -> bool {
    options.get(key).and_then(|v| v.as_bool().ok()).unwrap_or(false)
}

/// Option `key` of an options map as a number, or none when the map lacks it.
fn number_option(options: &Map, key: &str) -> R<Option<f64>> {
    match options.get(key).filter(|v| !v.is_unit()) {
        None => Ok(None),
        Some(value) => value.as_float().or_else(|_| value.as_int().map(|n| n as f64)).map(Some).map_err(|_| format!("{key} must be a number").into()),
    }
}

/// Write a new restriction-cloning protocol file and run it. Options: `enzymes`,
/// `vector_enzymes`, `cut_out`, `replace`, `name`, `keep_phosphates`, `pcr`, `tm` and `force`, as
/// for `slopgene protocol new`.
fn protocol_new(path: &str, vector: &str, insert: &str, options: Map) -> R<Dynamic> {
    let new = NewFile {
        vector: vector.into(),
        insert: insert.into(),
        enzymes: enzyme_names(&text_option(&options, "enzymes").unwrap_or_default())?,
        vector_enzymes: enzyme_names(&text_option(&options, "vector_enzymes").unwrap_or_default())?,
        cut_out: text_option(&options, "cut_out"),
        replace: text_option(&options, "replace"),
        name: text_option(&options, "name"),
        dephosphorylate: !flag_option(&options, "keep_phosphates"),
        pcr: flag_option(&options, "pcr"),
        tm: number_option(&options, "tm")?,
    };
    let path = PathBuf::from(path);
    let (plan, ran) = core(protocol::write_new(&path, &new, flag_option(&options, "force"), db()))?;
    Ok(run_value(&path, &plan, &ran, None))
}

/// Draw a protocol file as the bench the app shows and write it as SVG or PNG, by the extension
/// of `out`. Options: `dark`, and `scale` (the pixel density of a PNG, 2 unless set).
fn protocol_render(path: &str, out: &str, options: Map) -> R<Dynamic> {
    let path = PathBuf::from(path);
    let (plan, ran) = core(protocol::run_file(&path, db()))?;
    let bench = if flag_option(&options, "dark") { BenchOptions::dark() } else { BenchOptions::default() };
    let scene = render_bench(&plan, &ran, &bench, &ApproxMeasure);
    let scale = number_option(&options, "scale")?.unwrap_or(2.0) as f32;
    let target = PathBuf::from(out);
    files::save_scene(&scene, &target, scale).map_err(|e| e.to_string())?;
    Ok(to_dyn(serde_json::json!({ "output": target.to_string_lossy().replace('\\', "/"), "width": scene.width, "height": scene.height })))
}

/// Add a map to cut a piece from, or with `pcr` to copy a piece from. Options: `cut_out` (the
/// part), `enzymes` and `pcr`.
fn protocol_add(path: &str, map: &str, options: Map) -> R<Dynamic> {
    let enzymes = enzyme_names(&text_option(&options, "enzymes").unwrap_or_default())?;
    let pcr = flag_option(&options, "pcr");
    change_protocol(path, Change::AddMap { map: map.into(), cut_out: text_option(&options, "cut_out"), enzymes, pcr })
}

fn register_utilities(engine: &mut Engine) {
    engine.register_fn("revcomp", |seq: &str| String::from_utf8_lossy(&alphabet::revcomp(seq.as_bytes())).into_owned());
    engine.register_fn("complement", |seq: &str| String::from_utf8_lossy(&alphabet::complement(seq.as_bytes())).into_owned());
    engine.register_fn("gc", |seq: &str| alphabet::gc_fraction(seq.as_bytes()) * 100.0);
    engine.register_fn("translate", |seq: &str| String::from_utf8_lossy(&translate(seq.as_bytes(), GeneticCode::standard(), false)).into_owned());
    engine.register_fn("translate", |seq: &str, table: i64| -> R<String> {
        let code = GeneticCode::get(table as u32).ok_or("unknown genetic code")?;
        Ok(String::from_utf8_lossy(&translate(seq.as_bytes(), code, false)).into_owned())
    });
    engine.register_fn("tm", |seq: &str| -> R<f64> { Ok(primers::melting_temperature(&clean(seq)?, &TmConditions::default())) });
    engine.register_fn("reverse_translate", |protein: &str, table: &str| -> R<String> { reverse_translate_with(protein, table, &Map::new()) });
    engine.register_fn("reverse_translate", |protein: &str, table: &str, options: Map| -> R<String> { reverse_translate_with(protein, table, &options) });
    engine.register_fn("codon_tables", || -> Array {
        codon::builtin().iter().map(|t| to_dyn(serde_json::json!({ "key": t.key, "organism": t.organism, "aliases": t.aliases, "taxid": t.taxid }))).collect()
    });
    engine.register_fn("cai", |cds: &str, table: &str| -> R<f64> {
        let bases = clean(cds)?;
        if !bases.len().is_multiple_of(3) {
            return err("the coding sequence is not a whole number of codons");
        }
        Ok(codon::cai(&bases, codon_table_of(table)?, GeneticCode::standard()))
    });
    engine.register_fn("primer_report", |seq: &str| -> R<Dynamic> {
        let r = primers::analyze(&clean(seq)?, &TmConditions::default());
        Ok(to_dyn(serde_json::json!({
            "length": r.length, "tm": r.tm, "gc_percent": r.gc_percent, "self_any": r.self_any, "self_end": r.self_end,
            "end_stability": r.end_stability, "self_dimer": r.self_dimer,
            "three_prime_dimer": r.three_prime_dimer, "hairpin_stem": r.hairpin_stem, "warnings": r.warnings,
        })))
    });
    engine.register_fn("enzyme", |name: &str| -> R<Dynamic> {
        let e = db().get(name).ok_or_else(|| format!("unknown enzyme '{name}'"))?;
        let methylation: serde_json::Map<String, serde_json::Value> =
            Methylase::ALL.iter().map(|m| (m.name().to_string(), serde_json::json!(e.sensitivity.get(*m).name()))).collect();
        Ok(to_dyn(serde_json::json!({
            "name": e.name, "site": e.site_str(), "site_with_cuts": e.site_with_cuts(), "suppliers": e.supplier_names(), "methylation": methylation,
        })))
    });
    engine.register_fn("enzymes", |spec: &str| -> R<Array> { Ok(enzymes_from(spec)?.into_iter().map(|e| Dynamic::from(e.name.clone())).collect()) });
    engine.register_fn("today", clock::today_iso);
    engine.register_fn("join", |items: Array, separator: &str| -> String { items.iter().map(|v| v.to_string()).collect::<Vec<_>>().join(separator) });
    engine.register_fn("to_json", |value: Dynamic| -> R<String> {
        let v: serde_json::Value = rhai::serde::from_dynamic(&value)?;
        Ok(serde_json::to_string_pretty(&v).unwrap_or_default())
    });
    engine.register_fn("parse_json", |text: &str| -> R<Dynamic> {
        let v: serde_json::Value = serde_json::from_str(text).map_err(|e| e.to_string())?;
        Ok(to_dyn(v))
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    fn eval(src: &str) -> std::result::Result<Dynamic, String> {
        run(src, RunOptions::default())
    }

    #[test]
    fn build_edit_and_analyse() {
        let result = eval(
            r#"
            let d = new_dna("demo", "AAAAGAATTCAAAAAAAAAAGGATCCAAAA", "circular");
            d.add_feature("site1", "misc_feature", 5, 10, "forward");
            d.insert(1, "TT");
            let f = d.feature("site1");
            [d.length, f.start, f.end, d.cut_counts("EcoRI,BamHI").EcoRI, d.digest("EcoRI,BamHI").len()]
            "#,
        )
        .unwrap();
        let values: Vec<i64> = result.into_array().unwrap().into_iter().map(|v| v.as_int().unwrap()).collect();
        assert_eq!(values, vec![32, 7, 12, 1, 2]);
    }

    #[test]
    fn methylation_is_a_property_that_decides_the_blocked_sites() {
        // A new document is methylated as E. coli leaves it, so the XbaI site that overlaps GATC
        // is blocked; without Dam it cuts.
        let result = eval(
            r#"
            let d = new_dna("x", "AAAAAAAAAATCTAGATCAAAAAAAAAAAAAAAAAAAAAATCTAGAAAAAAAAAAA", "circular");
            let before = [d.methylation, d.sites("XbaI").len(), d.blocked_sites("XbaI").len(), d.blocked_sites("XbaI")[0].reason];
            d.methylation = "dam-";
            before + [d.methylation, d.sites("XbaI").len(), d.blocked_sites("XbaI").len()]
            "#,
        )
        .unwrap();
        let values: Vec<String> = result.into_array().unwrap().into_iter().map(|v| v.to_string()).collect();
        assert_eq!(values, vec!["Dam+ Dcm+ EcoKI+", "1", "1", "blocked by Dam methylation", "Dam- Dcm+ EcoKI+", "2", "0"]);
    }

    #[test]
    fn the_nearest_cuts_and_a_chosen_pair() {
        // A region of A and C between an EcoRI site and a BamHI site, and a vector with both.
        let result = eval(
            r#"
            let donor = new_dna("donor", "CACACACACACACACACGAATTCACACACACACACACACACACACAGGATCCACACACACACACACACAC", "circular");
            let vector = new_dna("vector", "ACACACACACACACGAATTCACACAGGATCCACACACACACACACACACACACACACACACACACACAC", "circular");
            let near = donor.nearest_cuts(22, 47, "common", #{ vector: vector, count: 1 });
            let piece = donor.excision(22, 47, "EcoRI", "BamHI", #{ vector: vector });
            [near.before[0].enzyme, near.before[0].distance, near.after[0].enzyme, near.after[0].vector_cuts, piece.directional, piece.left.cut, piece.vector.dropped]
            "#,
        )
        .unwrap();
        let values: Vec<String> = result.into_array().unwrap().into_iter().map(|v| v.to_string()).collect();
        assert_eq!(values, vec!["EcoRI", "3", "BamHI", "1", "true", "18", "11"]);
        let e = eval(r#"new_dna("x", "ACGTACGT").excision(2, 5, "EcoRI", "Nonsense")"#).unwrap_err();
        assert!(e.contains("unknown enzyme"), "{e}");
    }

    #[test]
    fn a_protocol_file_is_written_changed_and_run() {
        // A donor with geneX between an EcoRI site and a BamHI site, and a vector with both sites,
        // saved by the script into a folder of their own. A and C alone make no other sites.
        let folder = std::env::temp_dir().join(format!("slopgene-script-protocol-{}", std::process::id()));
        std::fs::create_dir_all(&folder).unwrap();
        let filler = |n: usize| "CA".repeat(n);
        let donor = format!("{}GAATTC{}GGATCC{}", filler(50), filler(100), filler(50));
        let vector = format!("{}GAATTC{}GGATCC{}", filler(100), filler(15), filler(100));
        let script = format!(
            r#"
            let dir = "{dir}";
            let donor = new_dna("donor", "{donor}", "circular");
            donor.add_feature("geneX", "CDS", 120, 300, "forward");
            donor.save(`${{dir}}/donor.gb`);
            new_dna("vector", "{vector}", "circular").save(`${{dir}}/vector.gb`);
            let file = `${{dir}}/geneX.json`;
            let made = protocol_new(file, `${{dir}}/vector.gb`, `${{dir}}/donor.gb`, #{{ cut_out: "geneX", enzymes: "EcoRI,BamHI" }});
            let other = protocol_keep(file, "insert", 2);
            let back = protocol_keep(file, "insert", 1);
            let added = protocol_add(file, `${{dir}}/donor.gb`, #{{ cut_out: "geneX", enzymes: "EcoRI,BamHI" }});
            let put = protocol_put(file, "insert_2", "product");
            let out = protocol_take_out(file, "insert_2", "product");
            let removed = protocol_remove_map(file, "donor_2");
            let left = protocol_leave_out(file, "cip");
            let cip = protocol_dephosphorylate(file, "backbone", "product");
            let turned = protocol_turn(file, "insert", "product", "forward");
            let cut = protocol_cut(file, "cut_donor", #{{ enzymes: "" }});
            let ran = protocol_run(file);
            [made.steps[made.steps.len() - 1].status, other.changed.sub_string(0, 22), back.changed.sub_string(0, 22), added.changed, put.changed, out.changed, removed.changed, left.changed, cip.changed, turned.changed, cut.changed, ran.steps[1].status]
            "#,
            dir = folder.to_string_lossy().replace('\\', "/"),
        );
        let result = eval(&script).unwrap();
        let values: Vec<String> = result.into_array().unwrap().into_iter().map(|v| v.to_string()).collect();
        assert_eq!(
            values,
            vec![
                "done",
                "insert keeps piece 2 (",
                "insert keeps piece 1 (",
                "added donor as donor_2; insert_2 keeps its piece",
                "product takes insert_2",
                "took insert_2 out of product",
                "took donor_2 out, 3 step(s) in all",
                "left cip out",
                "cip takes the 5' phosphates off backbone before product",
                "insert goes into product as given",
                "cut_donor has no enzymes; cut_vector follows it",
                "needs_choice",
            ]
        );
        // A change that cannot be made says why.
        let e = eval(&format!(r#"protocol_put("{}/geneX.json", "insert", "cut_donor")"#, folder.to_string_lossy().replace('\\', "/"))).unwrap_err();
        assert!(e.contains("neither a map the protocol opens nor a join"), "{e}");
        let e = eval(&format!(r#"protocol_turn("{}/geneX.json", "insert", "product", "sideways")"#, folder.to_string_lossy().replace('\\', "/"))).unwrap_err();
        assert!(e.contains("forward, reverse or either"), "{e}");
        let _ = std::fs::remove_dir_all(&folder);
    }

    #[test]
    fn a_pcr_lane_is_made_and_changed_by_scripts() {
        // Random bases, so primers anneal in one place, without the sites of EcoRI, BamHI or
        // BglII, which the vector then carries on purpose.
        fn random_dna(n: usize, mut x: u64) -> String {
            (0..n)
                .map(|_| {
                    x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[(x >> 33) as usize % 4] as char
                })
                .collect()
        }
        let clean = |seed: u64| (seed..).map(|s| random_dna(1000, s)).find(|s| !["GAATTC", "GGATCC", "AGATCT"].iter().any(|site| s.contains(site))).unwrap();
        let donor = clean(1);
        let vector = format!("{}GAATTC{}GGATCC{}", clean(2), &clean(3)[..20], clean(4));
        let folder = std::env::temp_dir().join(format!("slopgene-script-pcr-{}", std::process::id()));
        std::fs::create_dir_all(&folder).unwrap();
        let script = format!(
            r#"
            let dir = "{dir}";
            let donor = new_dna("donor", "{donor}", "circular");
            donor.add_feature("geneX", "CDS", 301, 600, "forward");
            donor.save(`${{dir}}/donor.gb`);
            new_dna("vector", "{vector}", "circular").save(`${{dir}}/vector.gb`);
            let file = `${{dir}}/geneX.json`;
            let made = protocol_new(file, `${{dir}}/vector.gb`, `${{dir}}/donor.gb`, #{{ cut_out: "geneX", enzymes: "EcoRI,BamHI", pcr: true }});
            let copy = made.steps[5];
            let kept = protocol_primers(file, "pcr_donor", #{{ pair: 2 }});
            let own = protocol_primers(file, "pcr_donor", #{{ forward: copy.primers[0].sequence, reverse: copy.primers[1].sequence }});
            let anew = protocol_primers(file, "pcr_donor", #{{ clear: true }});
            let aimed = protocol_primers(file, "pcr_donor", #{{ tm: 56 }});
            let back = protocol_cut_out(file, "donor");
            let again = protocol_copy_out(file, "donor");
            let added = protocol_add(file, `${{dir}}/donor.gb`, #{{ cut_out: "geneX", enzymes: "EcoRI,BamHI", pcr: true }});
            [copy.type, copy.primers.len(), copy.primer_pairs[0].pair, kept.changed.sub_string(0, 29), own.changed, anew.changed, aimed.changed, back.changed, again.changed, added.changed, made.steps[made.steps.len() - 1].status]
            "#,
            dir = folder.to_string_lossy().replace('\\', "/"),
        );
        let result = eval(&script).unwrap();
        let values: Vec<String> = result.into_array().unwrap().into_iter().map(|v| v.to_string()).collect();
        assert_eq!(
            values,
            vec![
                "amplify",
                "2",
                "1",
                "pcr_donor keeps primer pair 2",
                "pcr_donor uses the primers given",
                "pcr_donor designs its primers anew",
                "pcr_donor designs its primers anew, aiming at a Tm of 56.0 °C",
                "cut_pcr cuts the part out of donor again, without a PCR",
                "pcr_donor copies the part out of donor by PCR, and cut_pcr trims its tails",
                "added donor as donor_2, copied out by PCR; insert_2 keeps its piece",
                "done",
            ]
        );
        let e = eval(&format!(r#"protocol_primers("{}/geneX.json", "pcr_donor", #{{}})"#, folder.to_string_lossy().replace('\\', "/"))).unwrap_err();
        assert!(e.contains("say what to do with the primers"), "{e}");
        let _ = std::fs::remove_dir_all(&folder);
    }

    #[test]
    fn errors_are_readable() {
        let e = eval(r#"new_dna("x", "ACGT").subseq(3, 9)"#).unwrap_err();
        assert!(e.contains("outside the sequence"), "{e}");
        let e = eval(r#"new_dna("x", "ACGT").feature("nope")"#).unwrap_err();
        assert!(e.contains("no feature named"), "{e}");
    }

    #[test]
    fn utilities() {
        assert_eq!(eval(r#"revcomp("AACG")"#).unwrap().into_string().unwrap(), "CGTT");
        let tm = eval(r#"tm("GTAAAACGACGGCCAGT")"#).unwrap().as_float().unwrap();
        assert!((50.0..58.0).contains(&tm));
        assert!(!api_text().is_empty());
    }

    #[test]
    fn print_goes_to_the_buffer() {
        let buffer = Arc::new(Mutex::new(String::new()));
        let _ = run(r#"print("hello"); print(new_dna("n", "ACGT").length)"#, RunOptions { output: Some(buffer.clone()), ..RunOptions::default() }).unwrap();
        assert_eq!(buffer.lock().unwrap().as_str(), "hello\n4\n");
    }
}
