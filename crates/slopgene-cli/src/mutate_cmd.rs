//! `slopgene mutate`: site-directed mutagenesis, with the primers that make the change.

use crate::util::*;
use anyhow::{Result, bail};
use serde_json::{Value, json};
use slopgene_core::mutagenesis::{self, MutagenesisOptions, MutagenicPair};
use slopgene_core::primer_design::{Candidate, DesignOptions};
use slopgene_core::render::thousands;
use slopgene_core::span::parse_range;
use slopgene_core::*;
use std::path::PathBuf;

/// What the command was asked for.
pub struct MutatePlan<'a> {
    pub path: &'a str,
    /// The bases to change, as a 1-based range.
    pub range: Option<&'a str>,
    /// Insert after this base (1-based) instead.
    pub after: Option<usize>,
    /// The new bases; empty deletes the range.
    pub to: &'a str,
    pub tm: f64,
    /// How many primer pairs to list.
    pub pairs: usize,
    pub output: Option<&'a str>,
}

fn round(x: f64, places: i32) -> f64 {
    let scale = 10f64.powi(places);
    (x * scale).round() / scale
}

/// One designed primer with Primer3's numbers for it, its site on the product.
fn candidate_json(c: &Candidate, product_len: usize) -> Value {
    let (start, end) = c.site.to_1based(product_len);
    json!({
        "sequence": c.text(), "length": c.seq.len(), "anneals": c.annealing().len(), "tail": c.tail_len,
        "site": { "start": start, "end": end }, "strand": c.strand.name(),
        "tm": round(c.tm, 1), "gc_percent": round(c.gc_percent, 1), "self_any": c.self_any, "self_end": c.self_end,
        "end_stability": round(c.end_stability, 2), "other_sites": c.other_sites, "penalty": round(c.penalty, 3), "warnings": c.warnings,
    })
}

fn pair_json(p: &MutagenicPair, product_len: usize) -> Value {
    json!({
        "forward": candidate_json(&p.forward, product_len), "reverse": candidate_json(&p.reverse, product_len),
        "junction": p.junction + 1, "compl_any": p.compl_any, "compl_end": p.compl_end, "penalty": round(p.penalty, 3), "warnings": p.warnings,
    })
}

pub fn mutate(plan: &MutatePlan) -> Result<Output> {
    let path = PathBuf::from(plan.path);
    let doc = load(&path)?;
    let span = match (plan.range, plan.after) {
        (Some(range), None) => parse_range(range, doc.len(), doc.is_circular())?,
        (None, Some(after)) => {
            if after > doc.len() {
                bail!("--after {after} is past the end ({} bases)", doc.len());
            }
            Span::new(after, after)
        }
        (Some(_), Some(_)) => bail!("give --range or --after, not both"),
        (None, None) => bail!("say which bases change with --range A..B, or where new bases go with --after N"),
    };
    let to = if plan.to.is_empty() { Vec::new() } else { clean_dna(plan.to)? };
    if span.is_empty() && to.is_empty() {
        bail!("nothing to insert: give the new bases with --to");
    }
    let options = MutagenesisOptions {
        design: DesignOptions { target_tm: plan.tm, count: plan.pairs.max(1), ..DesignOptions::default() },
        ..MutagenesisOptions::default()
    };
    let m = mutagenesis::mutate(&doc, span, &to, &options)?;
    let seq_len = doc.len();
    let product_len = m.product.len();
    let n = m.product.primers.len();
    let (fwd, rev) = (&m.product.primers[n - 2], &m.product.primers[n - 1]);
    let (start, end) = m.change.span.to_1based(seq_len);
    // An insertion has no bases of its own on the template: it goes after a base.
    let change = if m.change.from.is_empty() {
        json!({ "after": if start == 1 { seq_len } else { start - 1 }, "from": "", "to": String::from_utf8_lossy(&m.change.to) })
    } else {
        json!({ "start": start, "end": end, "from": String::from_utf8_lossy(&m.change.from), "to": String::from_utf8_lossy(&m.change.to) })
    };
    let mut value = json!({
        "template": path_text(&path),
        "label": m.label,
        "kind": m.change.kind().name(),
        "change": change,
        "features": m.features,
        "effects": m.effects,
        "product": { "name": m.product.name, "length": product_len, "topology": m.product.topology.name() },
        "primers": { "forward": { "name": fwd.name, "sequence": fwd.seq }, "reverse": { "name": rev.name, "sequence": rev.seq } },
        "pairs": m.pairs.iter().map(|p| pair_json(p, product_len)).collect::<Vec<_>>(),
        "method": "back-to-back primers, whole-plasmid PCR, then kinase, ligase and DpnI (as in NEB's Q5 site-directed mutagenesis)",
    });

    let mut text = format!("{}: {}", m.label, m.change.kind().name());
    if !m.features.is_empty() {
        text.push_str(&format!(" in {}", m.features.join(", ")));
    }
    text.push('\n');
    if !m.effects.is_empty() {
        text.push_str(&format!("effect: {}\n", m.effects.join("; ")));
    }
    text.push_str(&format!("product: {}, {} bp\n", m.product.name, thousands(product_len)));
    let best = &m.pairs[0];
    let mut rows = vec![vec!["primer".into(), "sequence".into(), "length".into(), "anneals".into(), "Tm".into(), "warnings".into()]];
    for (primer, c) in [(fwd, &best.forward), (rev, &best.reverse)] {
        rows.push(vec![
            primer.name.clone(),
            primer.seq.clone(),
            primer.seq.len().to_string(),
            format!("{} nt", c.annealing().len()),
            format!("{:.1} °C", c.tm),
            c.warnings.join("; "),
        ]);
    }
    text.push_str(&table(&rows));
    if !best.warnings.is_empty() {
        text.push_str(&format!("warning: {}\n", best.warnings.join("; ")));
    }
    if m.pairs.len() > 1 {
        text.push_str(&format!("{} other pair{} in the JSON\n", m.pairs.len() - 1, if m.pairs.len() == 2 { "" } else { "s" }));
    }
    text.push_str("Copy the whole plasmid by PCR with both primers, treat the product with kinase, ligase and DpnI, and transform.\n");
    if let Some(out) = plan.output {
        let mut out_doc = m.product.clone();
        out_doc.meta.created = Some(today_iso());
        save(&out_doc, std::path::Path::new(out), None)?;
        value["written"] = json!(out);
        text.push_str(&format!("wrote {out}\n"));
    } else {
        value["product"]["sequence"] = json!(m.product.seq_str());
    }
    Ok(Output::new(value, text))
}
