//! FASTQ files: `@name description`, the bases, a `+` line, then one quality character per base.
//!
//! Qualities are read as Phred scores offset by 33, the encoding every current instrument and
//! tool writes. Each record becomes a linear DNA document with the qualities in its [`Trace`],
//! trimmed by quality like a Sanger read.

use crate::error::{Error, Result, parse_err};
use crate::model::{Document, Topology, Trace};

/// Read every record.
pub fn read(text: &str) -> Result<Vec<Document>> {
    let mut docs = Vec::new();
    let mut lines = text.lines().map(|l| l.trim_end_matches(['\r', ' ', '\t']));
    while let Some(line) = lines.next() {
        if line.is_empty() {
            continue;
        }
        let Some(header) = line.strip_prefix('@') else {
            return Err(parse_err(format!("FASTQ record {} does not start with '@'", docs.len() + 1)));
        };
        let header = header.trim();
        let (name, description) = header.split_once(char::is_whitespace).unwrap_or((header, ""));
        // The bases run up to the '+' line, which may repeat the name.
        let mut seq: Vec<u8> = Vec::new();
        let mut separated = false;
        for line in lines.by_ref() {
            if line.starts_with('+') {
                separated = true;
                break;
            }
            seq.extend(line.bytes().filter(|b| b.is_ascii_alphabetic() || *b == b'-' || *b == b'*'));
        }
        if !separated {
            return Err(parse_err(format!("FASTQ record '{name}' has no '+' line")));
        }
        // The qualities take as many characters as there are bases, over as many lines as it
        // takes; a quality line may itself start with '@', so the count decides where it ends.
        let mut quality: Vec<u8> = Vec::with_capacity(seq.len());
        while quality.len() < seq.len() {
            let Some(line) = lines.next() else {
                return Err(parse_err(format!("FASTQ record '{name}' ends before its qualities do")));
            };
            quality.extend(line.bytes().map(|b| b.saturating_sub(33)));
        }
        if quality.len() != seq.len() {
            return Err(parse_err(format!("FASTQ record '{name}' has {} bases and {} qualities", seq.len(), quality.len())));
        }
        let mut doc = Document::new_dna(name, seq.to_ascii_uppercase(), Topology::Linear);
        doc.meta.description = description.trim().to_string();
        let mut trace = Trace { quality, ..Trace::default() };
        trace.trimmed = trace.trim(doc.len(), Trace::TRIM_CUTOFF);
        doc.trace = Some(trace);
        docs.push(doc);
    }
    if docs.is_empty() {
        return Err(parse_err("no FASTQ records found"));
    }
    Ok(docs)
}

/// Write one record. A document without a quality for every base has nothing to put on the
/// fourth line, so it cannot be written as FASTQ.
pub fn write(doc: &Document) -> Result<String> {
    let quality = doc.trace.as_ref().map(|t| &t.quality).filter(|q| q.len() == doc.len()).ok_or_else(|| {
        let name = if doc.name.is_empty() { "the document" } else { &doc.name };
        Error::Unsupported(format!("{name} has no base qualities, so it cannot be written as FASTQ; write FASTA instead"))
    })?;
    let mut out = String::new();
    out.push('@');
    out.push_str(if doc.name.is_empty() { "unnamed" } else { &doc.name });
    if !doc.meta.description.is_empty() {
        out.push(' ');
        out.push_str(&doc.meta.description.replace('\n', " "));
    }
    out.push('\n');
    out.push_str(&doc.seq_str());
    out.push_str("\n+\n");
    out.extend(quality.iter().map(|&q| (q.min(93) + 33) as char));
    out.push('\n');
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_records_with_qualities_and_writes_them_back() {
        let text = "@read1 first read\nACGTACGT\n+read1\nIIII!!II\n@read2\nAC\nGT\n+\n@@\n@@\n";
        let docs = read(text).unwrap();
        assert_eq!(docs.len(), 2);
        assert_eq!(docs[0].name, "read1");
        assert_eq!(docs[0].meta.description, "first read");
        assert_eq!(docs[0].seq, b"ACGTACGT");
        assert_eq!(docs[0].trace.as_ref().unwrap().quality, vec![40, 40, 40, 40, 0, 0, 40, 40]);
        // A quality line that starts with '@' is still quality, as the count says so.
        assert_eq!(docs[1].seq, b"ACGT");
        assert_eq!(docs[1].trace.as_ref().unwrap().quality, vec![31; 4]);
        let written = write(&docs[0]).unwrap();
        assert_eq!(written, "@read1 first read\nACGTACGT\n+\nIIII!!II\n");
    }

    #[test]
    fn a_document_without_qualities_cannot_be_written() {
        let doc = Document::new_dna("x", b"ACGT", Topology::Linear);
        assert!(matches!(write(&doc), Err(Error::Unsupported(_))));
    }

    #[test]
    fn broken_records_are_errors() {
        assert!(read("ACGT\n").is_err());
        assert!(read("@r\nACGT\n").is_err());
        assert!(read("@r\nACGT\n+\nII\n").is_err());
    }
}
