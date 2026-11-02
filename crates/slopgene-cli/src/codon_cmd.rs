//! Codon commands: the usage tables, the usage of a coding sequence, reverse translation,
//! codon optimisation and the silent changes that add or remove a restriction site.

use crate::util::*;
use anyhow::{Result, anyhow, bail};
use serde_json::{Value, json};
use slopgene_core::codon::{self, CodonChoice, CodonTable, OptimizeOptions, ReverseMode, SilentChange};
use slopgene_core::translate::GeneticCode;
use slopgene_core::*;
use std::path::{Path, PathBuf};

fn round(x: f64, places: i32) -> f64 {
    let scale = 10f64.powi(places);
    (x * scale).round() / scale
}

/// The built-in table a name picks, or an error that lists them.
fn table_named(name: &str) -> Result<&'static CodonTable> {
    codon::table(name).ok_or_else(|| {
        let keys: Vec<&str> = codon::builtin().iter().map(|t| t.key.as_str()).collect();
        anyhow!("no codon usage table for '{name}'; the tables are {}", keys.join(", "))
    })
}

fn table_json(t: &CodonTable) -> Value {
    json!({ "key": t.key, "organism": t.organism, "aliases": t.aliases, "taxid": t.taxid, "coding_sequences": t.cds, "codons": t.codons, "source": t.source })
}

/// A coding sequence of a document: its bases read 5'->3' along its strand, and where it sits.
struct Cds {
    bases: Vec<u8>,
    span: Span,
    reverse: bool,
    label: String,
    code: &'static GeneticCode,
}

fn coding_sequence(doc: &Document, range: Option<&str>, feature: Option<&str>) -> Result<Cds> {
    if range.is_none() && feature.is_none() {
        bail!("name the coding sequence with --feature NAME or --range A..B");
    }
    if !doc.molecule.is_nucleic() {
        bail!("{} is a protein; codon tools need a DNA sequence", doc.name);
    }
    let region = resolve_region(doc, range, feature)?;
    if let Some(f) = &region.feature
        && f.segments.len() > 1
    {
        bail!("{} has {} segments; the codon tools work on one stretch of coding sequence", f.name, f.segments.len());
    }
    let reverse = region.strand == Strand::Reverse;
    let mut bases = alphabet::upper(&region.span.extract(&doc.seq));
    if reverse {
        bases = alphabet::revcomp(&bases);
    }
    if !bases.len().is_multiple_of(3) {
        bail!("{} is {} bases, not a whole number of codons", region.label, bases.len());
    }
    let code = region
        .feature
        .as_ref()
        .and_then(|f| f.qualifier_text("transl_table"))
        .and_then(|t| t.trim().parse::<u32>().ok())
        .and_then(GeneticCode::get)
        .unwrap_or_else(GeneticCode::standard);
    Ok(Cds { bases, span: region.span, reverse, label: region.label, code })
}

/// The built-in codon usage tables.
pub fn tables() -> Result<Output> {
    let mut rows = vec![vec!["table".into(), "organism".into(), "coding sequences".into(), "other names".into()]];
    for t in codon::builtin() {
        rows.push(vec![t.key.clone(), t.organism.clone(), t.cds.to_string(), t.aliases.join(", ")]);
    }
    let values: Vec<Value> = codon::builtin().iter().map(table_json).collect();
    Ok(Output::new(Value::Array(values), table(&rows)))
}

/// How a host would read a coding sequence: its CAI, GC content and rare codons.
pub fn usage(path: &str, range: Option<&str>, feature: Option<&str>, table_name: &str) -> Result<Output> {
    let doc = load(Path::new(path))?;
    let cds = coding_sequence(&doc, range, feature)?;
    let host = table_named(table_name)?;
    let cai = codon::cai(&cds.bases, host, cds.code);
    let gc = codon::gc_fraction(&cds.bases) * 100.0;
    let gc3 = codon::gc3_fraction(&cds.bases) * 100.0;
    let seq_len = doc.len();
    // Codons the host uses in under a tenth of their family are the slow ones.
    let mut rare = Vec::new();
    for (ii, codon) in cds.bases.as_chunks::<3>().0.iter().enumerate() {
        let Some(index) = codon::codon_index(codon) else { continue };
        let share = host.relative_usage(index, cds.code);
        if share < 0.10 {
            let top = if cds.reverse { cds.span.end - 3 * (ii + 1) } else { cds.span.start + 3 * ii };
            rare.push(json!({
                "codon": ii + 1, "bases": codon::codon_name(index), "amino_acid": (cds.code.amino_acids[index] as char).to_string(),
                "position": top % seq_len + 1, "relative_usage": round(share, 3), "per_thousand": round(host.per_thousand(index), 1),
            }));
        }
    }
    let value = json!({
        "file": path_text(Path::new(path)), "region": cds.label, "table": host.key, "organism": host.organism,
        "codons": cds.bases.len() / 3, "cai": round(cai, 3), "gc_percent": round(gc, 1), "gc3_percent": round(gc3, 1),
        "rare_codons": rare,
    });
    let mut text = format!(
        "{}: {} codons, CAI {cai:.3} for {}, GC {gc:.1}%, GC3 {gc3:.1}%, {} rare codon{} (under 10% of their family)\n",
        cds.label,
        cds.bases.len() / 3,
        host.organism,
        value["rare_codons"].as_array().map_or(0, Vec::len),
        if value["rare_codons"].as_array().map_or(0, Vec::len) == 1 { "" } else { "s" }
    );
    if let Some(list) = value["rare_codons"].as_array().filter(|l| !l.is_empty()) {
        let mut rows = vec![vec!["codon".into(), "bases".into(), "aa".into(), "position".into(), "share of family".into()]];
        for r in list.iter().take(40) {
            rows.push(vec![
                r["codon"].to_string(),
                r["bases"].as_str().unwrap_or("").into(),
                r["amino_acid"].as_str().unwrap_or("").into(),
                r["position"].to_string(),
                format!("{:.0}%", r["relative_usage"].as_f64().unwrap_or(0.0) * 100.0),
            ]);
        }
        text.push_str(&table(&rows));
        if list.len() > 40 {
            text.push_str(&format!("... and {} more (see --json)\n", list.len() - 40));
        }
    }
    Ok(Output::new(value, text))
}

/// A coding sequence for a protein, given as residues or as a protein file.
pub fn reverse_translate(protein: &str, table_name: &str, mode: &str, seed: u64, name: Option<&str>, output: Option<&str>) -> Result<Output> {
    let (residues, label) = if Path::new(protein).is_file() {
        let doc = load(Path::new(protein))?;
        if doc.molecule != Molecule::Protein {
            bail!("{} is not a protein file", doc.name);
        }
        (alphabet::upper(&doc.seq), doc.name.clone())
    } else {
        (alphabet::clean_protein(protein).map_err(|e| anyhow!(e))?, "protein".to_string())
    };
    if residues.is_empty() {
        bail!("the protein is empty");
    }
    let code = GeneticCode::standard();
    let table = table_named(table_name)?;
    let dna = match mode {
        "frequent" | "most-frequent" | "best" => codon::reverse_translate(&residues, table, code, ReverseMode::MostFrequent),
        "weighted" | "random" => codon::reverse_translate(&residues, table, code, ReverseMode::Weighted { seed }),
        "degenerate" => codon::degenerate_reverse_translate(&residues, code),
        other => bail!("--mode must be frequent, weighted or degenerate (got '{other}')"),
    };
    let dna_text = String::from_utf8_lossy(&dna).into_owned();
    let mut value = json!({
        "protein": String::from_utf8_lossy(&residues), "residues": residues.len(), "sequence": dna_text, "length": dna.len(),
        "table": table.key, "organism": table.organism, "mode": mode,
    });
    if mode != "degenerate" {
        value["cai"] = json!(round(codon::cai(&dna, table, code), 3));
    }
    let mut text = format!("{dna_text}\n{} codons for {} ({mode} codons)\n", residues.len(), table.organism);
    if let Some(out) = output {
        let doc_name = name.map(str::to_string).unwrap_or_else(|| format!("{label} coding sequence"));
        let mut doc = Document::new_dna(doc_name, dna.clone(), Topology::Linear);
        doc.methylation = Methylation::NONE;
        doc.meta.synthetic = Some(true);
        doc.meta.created = Some(today_iso());
        doc.meta.description = format!("Reverse translation of {label} with {} codon usage ({mode})", table.organism);
        let mut cds = Feature::new(label.clone(), "CDS", Span::new(0, dna.len()), Strand::Forward);
        cds.set_qualifier("translation", QualValue::Text(String::from_utf8_lossy(&residues).into_owned()));
        doc.features.push(cds);
        save(&doc, Path::new(out), None)?;
        value["written"] = json!(out);
        text.push_str(&format!("wrote {out}\n"));
    }
    Ok(Output::new(value, text))
}

/// What `optimize` was asked for.
pub struct OptimizePlan<'a> {
    pub path: &'a str,
    pub range: Option<&'a str>,
    pub feature: Option<&'a str>,
    pub table: &'a str,
    /// Enzymes whose sites the new sequence must not hold.
    pub avoid: Option<&'a str>,
    /// Draw codons at the host's frequencies instead of taking the most used one.
    pub matched: bool,
    pub seed: u64,
    pub max_run: usize,
    /// Allowed GC window as `LOW-HIGH` percent, such as `30-70`.
    pub gc: Option<&'a str>,
    pub output: Option<&'a str>,
    pub in_place: bool,
}

/// Rewrite a coding sequence for a host, keeping the protein.
pub fn optimize(plan: &OptimizePlan) -> Result<Output> {
    let path = PathBuf::from(plan.path);
    let mut doc = load(&path)?;
    let cds = coding_sequence(&doc, plan.range, plan.feature)?;
    let table = table_named(plan.table)?;
    let gc_range = match plan.gc {
        None => OptimizeOptions::default().gc_range,
        Some(text) if text.eq_ignore_ascii_case("none") => None,
        Some(text) => {
            let (low, high) = text.split_once('-').ok_or_else(|| anyhow!("--gc takes LOW-HIGH in percent, such as 30-70, or none"))?;
            let low: f64 = low.trim().parse().map_err(|_| anyhow!("--gc: '{low}' is not a number"))?;
            let high: f64 = high.trim().parse().map_err(|_| anyhow!("--gc: '{high}' is not a number"))?;
            Some((low / 100.0, high / 100.0))
        }
    };
    let options = OptimizeOptions {
        choice: if plan.matched { CodonChoice::Matched } else { CodonChoice::MostFrequent },
        seed: plan.seed,
        avoid_enzymes: plan.avoid.map(|a| a.split(',').map(|e| e.trim().to_string()).filter(|e| !e.is_empty()).collect()).unwrap_or_default(),
        max_run: plan.max_run,
        gc_range,
        ..OptimizeOptions::default()
    };
    let result = codon::optimize(&cds.bases, table, cds.code, &options)?;
    let seq_len = doc.len();
    let new_top = if cds.reverse { alphabet::revcomp(&result.seq) } else { result.seq.clone() };
    edit::replace(&mut doc, cds.span, &new_top)?;
    primers::refresh_binding_sites(&mut doc, &primers::BindingRules::default());

    let changes: Vec<Value> = result
        .changes
        .iter()
        .map(|c| {
            let top = if cds.reverse { cds.span.end - 3 * (c.codon + 1) } else { cds.span.start + 3 * c.codon };
            json!({
                "codon": c.codon + 1, "position": top % seq_len + 1, "from": String::from_utf8_lossy(&c.old), "to": String::from_utf8_lossy(&c.new),
                "amino_acid": (c.amino_acid as char).to_string(),
            })
        })
        .collect();
    let mut value = json!({
        "file": path_text(&path), "region": cds.label, "table": table.key, "organism": table.organism,
        "codons": cds.bases.len() / 3, "changed": result.changes.len(),
        "cai_before": round(result.cai_before, 3), "cai_after": round(result.cai_after, 3),
        "gc_before": round(result.gc_before * 100.0, 1), "gc_after": round(result.gc_after * 100.0, 1),
        "gc3_before": round(result.gc3_before * 100.0, 1), "gc3_after": round(result.gc3_after * 100.0, 1),
        "protein": String::from_utf8_lossy(&result.protein), "sequence": String::from_utf8_lossy(&result.seq),
        "unmet": result.unmet, "changes": changes,
    });
    let mut text = format!(
        "{}: {} of {} codons changed for {}; CAI {:.3} -> {:.3}, GC {:.1}% -> {:.1}%, GC3 {:.1}% -> {:.1}%\n",
        cds.label,
        result.changes.len(),
        cds.bases.len() / 3,
        table.organism,
        result.cai_before,
        result.cai_after,
        result.gc_before * 100.0,
        result.gc_after * 100.0,
        result.gc3_before * 100.0,
        result.gc3_after * 100.0
    );
    for problem in &result.unmet {
        text.push_str(&format!("still broken: {problem}\n"));
    }
    if plan.output.is_some() || plan.in_place {
        doc.meta.modified = Some(today_iso());
        let target = plan.output.map(PathBuf::from).unwrap_or_else(|| path.clone());
        if plan.output.is_none() {
            refuse_lossy_in_place(&doc, &path)?;
        }
        save(&doc, &target, None)?;
        value["written"] = json!(path_text(&target));
        text.push_str(&format!("wrote {}\n", path_text(&target)));
    } else {
        text.push_str("nothing written: add -o FILE for a new file, or --in-place to change this one\n");
    }
    Ok(Output::new(value, text))
}

fn silent_change_json(c: &SilentChange, seq_len: usize) -> Value {
    let (start, end) = c.site.to_1based(seq_len);
    let site_ref = |s: &codon::SiteRef| {
        let (a, b) = Span::new(s.start, s.start + s.len).normalize(seq_len).to_1based(seq_len);
        json!({ "enzyme": s.enzyme, "start": a, "end": b, "strand": s.strand.name() })
    };
    json!({
        "enzyme": c.enzyme, "action": c.kind.name(),
        "site": { "start": start, "end": end, "strand": c.strand.name() },
        "cut": c.cut.map(|p| p.max(1)),
        "substitutions": c.subs.iter().map(|s| json!({ "position": s.pos + 1, "from": (s.from as char).to_string(), "to": (s.to as char).to_string() })).collect::<Vec<_>>(),
        "codons": c.codons.iter().map(|e| json!({
            "codon": e.codon + 1, "from": String::from_utf8_lossy(&e.old), "to": String::from_utf8_lossy(&e.new), "amino_acid": (e.amino_acid as char).to_string(),
        })).collect::<Vec<_>>(),
        "also_created": c.also_created.iter().map(site_ref).collect::<Vec<_>>(),
        "also_destroyed": c.also_destroyed.iter().map(site_ref).collect::<Vec<_>>(),
    })
}

/// The silent changes that add or remove sites of the given enzymes inside a coding sequence,
/// and, with `apply`, one of them made.
pub fn silent_sites(
    path: &str,
    range: Option<&str>,
    feature: Option<&str>,
    enzymes: &str,
    max_changes: usize,
    apply: Option<usize>,
    output: Option<&str>,
) -> Result<Output> {
    let path = PathBuf::from(path);
    let mut doc = load(&path)?;
    let cds = coding_sequence(&doc, range, feature)?;
    let enzymes = enzyme_db().set(enzymes)?;
    let changes = codon::silent_site_changes(&doc.seq, doc.is_circular(), cds.span, cds.reverse, &enzymes, cds.code, max_changes);
    let seq_len = doc.len();
    let mut value = json!({
        "file": path_text(&path), "region": cds.label, "enzymes": enzymes.iter().map(|e| e.name.clone()).collect::<Vec<_>>(),
        "changes": changes.iter().map(|c| silent_change_json(c, seq_len)).collect::<Vec<_>>(),
    });
    let mut text = String::new();
    if changes.is_empty() {
        text.push_str(&format!(
            "{}: no silent change adds or removes a site of {} with up to {} substitutions\n",
            cds.label,
            value["enzymes"],
            max_changes.clamp(1, 2)
        ));
    } else {
        let mut rows = vec![vec!["#".into(), "enzyme".into(), "action".into(), "site".into(), "substitutions".into(), "codons".into(), "side effects".into()]];
        for (ii, c) in changes.iter().enumerate().take(60) {
            let (start, end) = c.site.to_1based(seq_len);
            let subs: Vec<String> = c.subs.iter().map(|s| format!("{}{}>{}", s.pos + 1, s.from as char, s.to as char)).collect();
            let codons: Vec<String> = c
                .codons
                .iter()
                .map(|e| format!("{}{} {}>{}", e.amino_acid as char, e.codon + 1, String::from_utf8_lossy(&e.old), String::from_utf8_lossy(&e.new)))
                .collect();
            let effects = c.side_effects();
            rows.push(vec![
                (ii + 1).to_string(),
                c.enzyme.clone(),
                c.kind.name().into(),
                format!("{start}..{end}"),
                subs.join(", "),
                codons.join(", "),
                if effects == 0 { String::new() } else { format!("{effects} other site{}", if effects == 1 { "" } else { "s" }) },
            ]);
        }
        text.push_str(&table(&rows));
        if changes.len() > 60 {
            text.push_str(&format!("... and {} more (see --json)\n", changes.len() - 60));
        }
    }
    if let Some(n) = apply {
        let Some(change) = n.checked_sub(1).and_then(|ii| changes.get(ii)) else {
            bail!("--apply {n}: there are {} changes to choose from", changes.len());
        };
        for s in &change.subs {
            edit::replace(&mut doc, Span::new(s.pos, s.pos + 1), &[s.to])?;
        }
        primers::refresh_binding_sites(&mut doc, &primers::BindingRules::default());
        doc.meta.modified = Some(today_iso());
        let target = output.map(PathBuf::from).unwrap_or_else(|| path.clone());
        if output.is_none() {
            refuse_lossy_in_place(&doc, &path)?;
        }
        save(&doc, &target, None)?;
        value["applied"] = json!(n);
        value["written"] = json!(path_text(&target));
        text.push_str(&format!("applied change {n} ({} {} site); wrote {}\n", change.kind.name(), change.enzyme, path_text(&target)));
    }
    Ok(Output::new(value, text))
}
