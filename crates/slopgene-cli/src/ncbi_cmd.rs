//! `slopgene fetch`: records from NCBI by accession, saved as files to work on.

use crate::util::*;
use anyhow::{Result, anyhow, bail};
use serde_json::{Value, json};
use slopgene_core::io::Format;
use slopgene_core::ncbi::{self, Request};
use slopgene_core::render::thousands;
use std::path::{Path, PathBuf};

/// Fetch each accession and write it as a file: SnapGene unless `to` or the name of `output`
/// says otherwise, in the working folder unless `out_dir` names another.
pub fn fetch(
    accessions: &[String],
    range: Option<&str>,
    revcomp: bool,
    to: Option<&str>,
    output: Option<&str>,
    out_dir: Option<&str>,
    force: bool,
) -> Result<Output> {
    let range = range.map(ncbi::parse_range).transpose()?;
    let format = match (to, output) {
        (Some(t), _) => parse_format(t)?,
        (None, Some(o)) => Format::from_path(Path::new(o)).ok_or_else(|| anyhow!("cannot tell the format from '{o}'; add --to"))?,
        (None, None) => Format::SnapGene,
    };
    if output.is_some() && accessions.len() > 1 {
        bail!("-o names one output file; with several accessions use --out-dir");
    }
    let mut values = Vec::new();
    let mut lines = Vec::new();
    for accession in accessions {
        let doc = ncbi::fetch(&Request { accession: accession.clone(), range, revcomp })?;
        let target = match (output, out_dir) {
            (Some(o), _) => PathBuf::from(o),
            (None, dir) => dir.map(PathBuf::from).unwrap_or_default().join(format!("{}.{}", doc.name, format.extension(doc.molecule))),
        };
        if target.exists() && !force {
            bail!("{} exists; pass --force to overwrite", path_text(&target));
        }
        if let Some(dir) = target.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(dir)?;
        }
        save(&doc, &target, Some(format))?;
        let unit = if doc.molecule.is_nucleic() { "bp" } else { "aa" };
        values.push(json!({
            "accession": accession,
            "name": doc.name,
            "description": doc.meta.description,
            "length": doc.len(),
            "topology": doc.topology.name(),
            "molecule": doc.molecule.name(),
            "features": doc.features.len(),
            "output": path_text(&target),
            "format": format.name(),
        }));
        lines.push(format!("{accession} -> {} ({} {unit} {}, {} features)", path_text(&target), thousands(doc.len()), doc.topology.name(), doc.features.len()));
    }
    Ok(Output::new(Value::Array(values), lines.join("\n")))
}
