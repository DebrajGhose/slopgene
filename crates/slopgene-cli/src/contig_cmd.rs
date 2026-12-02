//! `slopgene contigs`: lay overlapping reads over one another and write what they agree on.

use crate::util::*;
use anyhow::{Result, bail};
use serde_json::json;
use slopgene_core::assemble::{self, AssembleOptions, Assembly, Contig};
use slopgene_core::io::Format;
use slopgene_core::render::thousands;
use slopgene_core::{Document, Molecule};
use std::path::{Path, PathBuf};

/// What `slopgene contigs` assembles and where it writes it.
pub struct ContigPlan<'a> {
    pub reads: &'a [String],
    pub recursive: bool,
    pub min_overlap: usize,
    pub min_identity: f64,
    /// Keep each read's poor ends instead of trimming them by quality.
    pub no_trim: bool,
    /// Close a contig whose two ends overlap into a circle.
    pub circular: bool,
    pub name: Option<&'a str>,
    /// Write the consensus here. Several contigs get `_1`, `_2` and so on before the extension.
    pub output: Option<&'a str>,
    pub format: Option<Format>,
    pub force: bool,
}

/// One contig as JSON: the consensus, where each read sits in it, and what they disagreed on.
fn contig_json(contig: &Contig, path: Option<&Path>) -> serde_json::Value {
    let len = contig.doc.len();
    let reads: Vec<serde_json::Value> = contig
        .reads
        .iter()
        .map(|r| {
            let (start, end) = r.span.to_1based(len.max(1));
            let (used_start, used_end) = r.used.to_1based(r.used.len().max(1) + r.used.start);
            json!({
                "name": r.name,
                "start": start,
                "end": end,
                "reverse": r.reverse,
                "used": { "start": used_start, "end": used_end },
                "identity": (r.identity * 1000.0).round() / 1000.0,
            })
        })
        .collect();
    let disagreements: Vec<serde_json::Value> = contig
        .disagreements
        .iter()
        .map(|d| {
            json!({
                "position": d.at + 1,
                "consensus": (d.consensus as char).to_string(),
                "votes": d.votes.iter().map(|&(base, count, weight)| json!({ "base": (base as char).to_string(), "reads": count, "quality": weight })).collect::<Vec<_>>(),
                "description": d.describe(),
            })
        })
        .collect();
    let quality = contig.doc.trace.as_ref().map(|t| (t.mean_quality() * 10.0).round() / 10.0);
    let mut value = json!({
        "name": contig.doc.name,
        "length": len,
        "circular": contig.doc.is_circular(),
        "circular_overlap": contig.circular_overlap,
        "molecule_length": contig.circular_overlap.map(|o| len - o),
        "reads": reads,
        "read_more_than_once": contig.overlapped(),
        "mean_quality": quality,
        "disagreements": disagreements,
        "summary": contig.summary(),
    });
    if let Some(path) = path {
        value["output"] = json!(path_text(path));
    }
    value
}

/// One contig in the words a person reads.
fn contig_text(contig: &Contig, path: Option<&Path>) -> String {
    let len = contig.doc.len();
    let mut rows = vec![vec!["read".into(), "lies on".into(), "strand".into(), "matched".into()]];
    for r in &contig.reads {
        let (start, end) = r.span.to_1based(len.max(1));
        rows.push(vec![
            r.name.clone(),
            format!("{}..{}", thousands(start), thousands(end)),
            if r.reverse { "reverse".into() } else { "forward".into() },
            format!("{:.1}%", r.identity * 100.0),
        ]);
    }
    let mut out = format!("{}: {}\n{}", contig.doc.name, contig.summary(), table(&rows));
    for said in contig.disagreements.iter().take(20) {
        out.push_str(&format!("\n  {}", said.describe()));
    }
    if contig.disagreements.len() > 20 {
        out.push_str(&format!("\n  and {} more", contig.disagreements.len() - 20));
    }
    if let Some(path) = path {
        out.push_str(&format!("\nwrote {}", path_text(path)));
    }
    out
}

/// Where contig `index` of `total` is written, given the path asked for. One contig keeps the
/// path as given; several get a number before the extension so none overwrites another.
fn target_for(output: &str, index: usize, total: usize) -> PathBuf {
    let path = PathBuf::from(output);
    if total <= 1 {
        return path;
    }
    let stem = path.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| "contig".into());
    let extension = path.extension().map(|e| format!(".{}", e.to_string_lossy())).unwrap_or_default();
    path.with_file_name(format!("{stem}_{}{extension}", index + 1))
}

/// Assemble the reads and, when asked, write each consensus out.
pub fn contigs(plan: &ContigPlan) -> Result<Output> {
    let paths = expand_paths(plan.reads, plan.recursive)?;
    if paths.is_empty() {
        bail!("no read files found");
    }
    let mut reads: Vec<Document> = Vec::new();
    let mut skipped: Vec<String> = Vec::new();
    // Every record of every file: a plate of reads often arrives as one multi-record FASTQ,
    // and assembling only its first record would quietly leave the rest out of the contig.
    for path in &paths {
        for doc in load_all(path)? {
            if doc.molecule != Molecule::Dna || doc.is_empty() {
                skipped.push(format!("{} ({})", doc.name, path_text(path)));
                continue;
            }
            reads.push(doc);
        }
    }
    if reads.is_empty() {
        bail!("none of those files holds a DNA read");
    }
    let options = AssembleOptions {
        min_overlap: plan.min_overlap,
        min_identity: plan.min_identity,
        trim: !plan.no_trim,
        name: plan.name.unwrap_or_default().to_string(),
        close_circles: plan.circular,
    };
    let Assembly { contigs, unplaced } = assemble::assemble(&reads, &options)?;

    // Each consensus written, when a path was given.
    let mut written: Vec<Option<PathBuf>> = vec![None; contigs.len()];
    if let Some(output) = plan.output {
        for (ii, contig) in contigs.iter().enumerate() {
            let target = target_for(output, ii, contigs.len());
            if target.exists() && !plan.force {
                bail!("{} is already there; pass --force to replace it", path_text(&target));
            }
            save(&contig.doc, &target, plan.format)?;
            written[ii] = Some(target);
        }
    }

    let value = json!({
        "reads": reads.len(),
        "contigs": contigs.iter().zip(&written).map(|(c, p)| contig_json(c, p.as_deref())).collect::<Vec<_>>(),
        "unplaced": unplaced,
        "skipped": skipped,
        "min_overlap": assemble::least_overlap(&options),
        "trimmed": options.trim,
    });
    let mut text = match contigs.len() {
        1 => String::new(),
        n => format!("{n} contigs from {} reads\n\n", reads.len()),
    };
    text.push_str(&contigs.iter().zip(&written).map(|(c, p)| contig_text(c, p.as_deref())).collect::<Vec<_>>().join("\n\n"));
    if !unplaced.is_empty() {
        text.push_str(&format!("\n\nnot placed: {} (no long enough overlap with the rest)", unplaced.join(", ")));
    }
    if !skipped.is_empty() {
        text.push_str(&format!("\nnot DNA, left out: {}", skipped.join(", ")));
    }
    Ok(Output::new(value, text))
}
