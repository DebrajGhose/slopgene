//! `slopgene crispr`: list the guide RNAs a nuclease could use on a map.

use crate::util::*;
use anyhow::{Result, anyhow, bail};
use serde_json::json;
use slopgene_core::crispr::{self, Guide, GuideOptions};
use slopgene_core::render::thousands;
use slopgene_core::{Document, Strand};
use std::path::PathBuf;

/// What `slopgene crispr` looks for.
pub struct CrisprPlan<'a> {
    pub path: &'a str,
    pub nuclease: &'a str,
    /// Only guides that cut inside this stretch, 1-based and inclusive.
    pub range: Option<&'a str>,
    /// Only guides that cut inside this feature.
    pub feature: Option<&'a str>,
    /// Other files to look for off-target sites in, besides the map itself.
    pub against: &'a [String],
    pub recursive: bool,
    /// How many bases may differ before a place stops counting as an off-target.
    pub max_mismatches: usize,
    /// At most this many guides, best first. 0 for all of them.
    pub max: usize,
    /// Leave guides with a warning out.
    pub clean_only: bool,
}

/// One guide as JSON.
fn guide_json(guide: &Guide, len: usize) -> serde_json::Value {
    let (start, end) = guide.span.to_1based(len.max(1));
    let off: Vec<serde_json::Value> = guide
        .off_targets
        .iter()
        .map(|o| {
            let (a, b) = o.span.to_1based(len.max(1));
            json!({ "in": o.in_sequence, "start": a, "end": b, "strand": strand_name(o.strand), "mismatches": o.mismatches })
        })
        .collect();
    json!({
        "spacer": guide.text(),
        "pam": String::from_utf8_lossy(&guide.pam),
        "start": start,
        "end": end,
        "strand": strand_name(guide.strand),
        "cut": guide.cut.0,
        "cut_other_strand": guide.cut.1,
        "gc_percent": (guide.gc * 1000.0).round() / 10.0,
        "in_features": guide.in_features,
        "off_targets": off,
        "exact_off_targets": guide.exact_off_targets(),
        "warnings": guide.warnings,
    })
}

fn strand_name(strand: Strand) -> &'static str {
    if strand == Strand::Reverse { "reverse" } else { "forward" }
}

/// List the guides.
pub fn crispr(plan: &CrisprPlan) -> Result<Output> {
    let nuclease = crispr::nuclease(plan.nuclease).ok_or_else(|| {
        let names: Vec<&str> = crispr::NUCLEASES.iter().map(|n| n.name).collect();
        anyhow!("no nuclease called {}; try one of {}", plan.nuclease, names.join(", "))
    })?;
    let path = PathBuf::from(plan.path);
    let doc = load(&path)?;
    let len = doc.len();
    // The stretch to cut in, when one was asked for.
    let within = match (plan.range, plan.feature) {
        (None, None) => None,
        _ => Some(resolve_region(&doc, plan.range, plan.feature)?.span),
    };
    let options = GuideOptions { nuclease, within, max_mismatches: plan.max_mismatches };
    let mut guides = crispr::guides(&doc, &options)?;

    // Off-targets: the map itself always, and whatever else was named.
    let others: Vec<Document> = match plan.against.is_empty() {
        true => Vec::new(),
        false => expand_paths(plan.against, plan.recursive)?.iter().filter_map(|p| load(p).ok()).collect(),
    };
    let mut searched: Vec<&Document> = vec![&doc];
    searched.extend(others.iter());
    crispr::off_targets(&mut guides, &searched, &options);

    if plan.clean_only {
        guides.retain(|g| g.warnings.is_empty() && g.off_targets.is_empty());
    }
    // Fewest other places it could cut first, then fewest warnings, then along the molecule.
    guides.sort_by_key(|g| (g.exact_off_targets(), g.off_targets.len(), g.warnings.len(), g.span.start));
    let total = guides.len();
    if plan.max > 0 {
        guides.truncate(plan.max);
    }
    if guides.is_empty() {
        bail!("no {} guide fits there", nuclease.name);
    }

    let mut rows = vec![vec!["spacer".into(), "PAM".into(), "cuts at".into(), "strand".into(), "GC".into(), "in".into(), "elsewhere".into(), "note".into()]];
    for guide in &guides {
        let elsewhere = match (guide.exact_off_targets(), guide.off_targets.len()) {
            (0, 0) => "none".to_string(),
            (0, near) => format!("{near} near"),
            (exact, near) => format!("{exact} exact, {} near", near - exact),
        };
        rows.push(vec![
            guide.text(),
            String::from_utf8_lossy(&guide.pam).into_owned(),
            thousands(guide.cut.0),
            strand_name(guide.strand).into(),
            format!("{:.0}%", guide.gc * 100.0),
            guide.in_features.join(", "),
            elsewhere,
            guide.warnings.first().cloned().unwrap_or_default(),
        ]);
    }
    let mut text = format!("{} guides for {} in {}", total, nuclease.name, doc.name);
    if plan.max > 0 && total > guides.len() {
        text.push_str(&format!(", the best {} shown", guides.len()));
    }
    text.push('\n');
    text.push_str(&table(&rows));
    text.push_str("\nNo efficiency score is given: the published ones are trained models, and a made-up number would rank these wrongly.");

    let value = json!({
        "file": path_text(&path),
        "document": doc.name,
        "nuclease": { "name": nuclease.name, "pam": nuclease.pam, "pam_after": nuclease.pam_after, "guide_length": nuclease.guide_len, "blunt": nuclease.cut.is_blunt() },
        "found": total,
        "searched": searched.iter().map(|d| d.name.clone()).collect::<Vec<_>>(),
        "guides": guides.iter().map(|g| guide_json(g, len)).collect::<Vec<_>>(),
        "efficiency_score": serde_json::Value::Null,
    });
    Ok(Output::new(value, text))
}

/// The nucleases this knows, for `--nucleases`.
pub fn nucleases() -> Result<Output> {
    let mut rows = vec![vec!["name".into(), "PAM".into(), "where".into(), "guide".into(), "cut".into(), "note".into()]];
    for n in crispr::NUCLEASES {
        rows.push(vec![
            n.name.into(),
            n.pam.into(),
            if n.pam_after { "3' of the guide".into() } else { "5' of the guide".into() },
            format!("{} nt", n.guide_len),
            if n.cut.is_blunt() { "blunt".into() } else { "staggered".to_string() },
            n.note.into(),
        ]);
    }
    let value = json!({
        "nucleases": crispr::NUCLEASES
            .iter()
            .map(|n| json!({ "name": n.name, "pam": n.pam, "pam_after": n.pam_after, "guide_length": n.guide_len, "blunt": n.cut.is_blunt(), "note": n.note }))
            .collect::<Vec<_>>()
    });
    Ok(Output::new(value, table(&rows)))
}
