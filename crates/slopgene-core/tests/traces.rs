//! Sanger traces against SnapGene's own sample project: the two SCF reads of its "Align to DNA
//! Reference" tutorial must read, trim and align to the reference map they were sequenced from.
//!
//! The sample files ship with SnapGene and are not part of this repository, so this test runs
//! only where SnapGene is installed (or `SLOPGENE_SNAPGENE_SAMPLES` points at the sample
//! project), and passes without checking anything elsewhere. `SLOPGENE_TRACES` may name more
//! folders of `.ab1` and `.scf` files (separated by `;` on Windows and `:` elsewhere), and every
//! trace in them must then read as a consistent document.

use slopgene_core::align::align_read;
use slopgene_core::*;
use std::path::{Path, PathBuf};

fn samples() -> Option<PathBuf> {
    let dir = std::env::var("SLOPGENE_SNAPGENE_SAMPLES")
        .map(PathBuf::from)
        .unwrap_or_else(|_| PathBuf::from("C:\\Program Files\\SnapGene\\sampleData\\Sample project"));
    dir.exists().then_some(dir)
}

/// Every trace file under `dir`.
fn traces_in(dir: &Path, out: &mut Vec<PathBuf>) {
    let Ok(entries) = std::fs::read_dir(dir) else { return };
    for entry in entries.flatten() {
        let path = entry.path();
        if path.is_dir() {
            traces_in(&path, out);
        } else if path.extension().and_then(|e| e.to_str()).is_some_and(|e| matches!(e.to_ascii_lowercase().as_str(), "ab1" | "scf" | "fastq" | "fq")) {
            out.push(path);
        }
    }
}

/// What every read must satisfy, whatever file it came from.
fn check_read(path: &Path, doc: &Document) {
    let name = path.display();
    assert!(!doc.is_empty(), "{name}: no bases");
    assert_eq!(doc.molecule, Molecule::Dna, "{name}");
    assert!(!doc.is_circular(), "{name}");
    let trace = doc.trace.as_ref().unwrap_or_else(|| panic!("{name}: no trace"));
    if !trace.quality.is_empty() {
        assert_eq!(trace.quality.len(), doc.len(), "{name}: one quality per base");
    }
    if !trace.peaks.is_empty() {
        assert_eq!(trace.peaks.len(), doc.len(), "{name}: one peak per base");
        let samples = trace.channels.iter().map(Vec::len).max().unwrap_or(0);
        assert!(samples > 0, "{name}: peaks without a signal");
        assert!(trace.peaks.iter().all(|&p| (p as usize) < samples), "{name}: a peak lies outside the signal");
        assert!(trace.peaks.windows(2).all(|w| w[0] <= w[1]), "{name}: peaks out of order");
    }
    let usable = doc.usable();
    assert!(usable.end <= doc.len() && !usable.is_empty(), "{name}: trimmed to {usable:?}");
}

#[test]
fn every_trace_reads_consistently() {
    let mut dirs: Vec<PathBuf> = samples().into_iter().collect();
    if let Ok(list) = std::env::var("SLOPGENE_TRACES") {
        let sep = if cfg!(windows) { ';' } else { ':' };
        dirs.extend(list.split(sep).filter(|s| !s.is_empty()).map(PathBuf::from));
    }
    let mut files = Vec::new();
    for dir in &dirs {
        traces_in(dir, &mut files);
    }
    for path in &files {
        for doc in io::read_path(path).unwrap_or_else(|e| panic!("{}: {e}", path.display())) {
            check_read(path, &doc);
        }
    }
}

#[test]
fn sample_reads_align_to_their_reference() {
    let Some(dir) = samples() else { return };
    let folder = dir.join("3. Validating Results").join("2. Align to DNA Reference");
    let reference = io::read_one(folder.join("KM018300 - SYFP2_CAT.dna")).unwrap();
    for (file, forward) in [("SYFP2_CAT_F.scf", true), ("SYFP2_CAT_R.scf", false)] {
        let read = io::read_one(folder.join(file)).unwrap();
        check_read(&folder.join(file), &read);
        let trace = read.trace.as_ref().unwrap();
        assert!(trace.has_quality(read.len()), "{file}: SCF files carry qualities");
        // The trimming must keep most of the read and drop some of its ends.
        let usable = read.usable();
        assert!(usable.len() > read.len() / 2, "{file}: trimmed to {} of {} bases", usable.len(), read.len());
        assert!(usable.len() < read.len(), "{file}: nothing trimmed");
        let bases = read.subseq(usable);
        let aln = align_read(&reference, &bases, false).unwrap_or_else(|| panic!("{file} does not align"));
        assert!(aln.identity() > 98.0, "{file}: identity {:.1}%", aln.identity());
        assert_eq!(!aln.reverse, forward, "{file}: strand");
    }
}
