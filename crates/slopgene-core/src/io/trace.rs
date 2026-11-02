//! Sanger sequencing traces: ABIF files (`.ab1`, from Applied Biosystems instruments) and SCF
//! files (`.scf`, the Staden package's format).
//!
//! Both carry the called bases, a quality for each call, the sample at which each call's peak
//! sits, and the signal of the four dyes. A read comes back as a linear DNA document whose
//! [`Trace`] holds those extras, so an alignment can trim the low-quality ends and a viewer can
//! draw the chromatogram under the bases.
//!
//! ABIF is read as Applied Biosystems describes it in its published file format specification:
//! a header, then a directory of tagged entries, each naming typed data somewhere in the file.
//! SCF is read as the Staden package documents it (Dear and Staden 1992, and the `io_lib` notes
//! on versions 2 and 3): a header, the samples, the bases and a block of comments. Neither
//! reader was written from any program's code.

use crate::error::{Error, Result, parse_err};
use crate::model::{Document, Topology, Trace};

/// Whether `bytes` start like an ABIF file.
pub fn is_abif(bytes: &[u8]) -> bool {
    bytes.len() >= 4 && &bytes[..4] == b"ABIF"
}

/// Whether `bytes` start like an SCF file.
pub fn is_scf(bytes: &[u8]) -> bool {
    bytes.len() >= 4 && &bytes[..4] == b".scf"
}

fn too_short() -> Error {
    parse_err("the trace file ends too soon")
}

fn u16_at(bytes: &[u8], at: usize) -> Result<u16> {
    bytes.get(at..at + 2).map(|b| u16::from_be_bytes([b[0], b[1]])).ok_or_else(too_short)
}

fn u32_at(bytes: &[u8], at: usize) -> Result<u32> {
    bytes.get(at..at + 4).map(|b| u32::from_be_bytes([b[0], b[1], b[2], b[3]])).ok_or_else(too_short)
}

fn slice_at(bytes: &[u8], at: usize, len: usize) -> Result<&[u8]> {
    at.checked_add(len).and_then(|end| bytes.get(at..end)).ok_or_else(too_short)
}

/// Big-endian 16-bit values, two bytes each.
fn u16s(bytes: &[u8]) -> Vec<u16> {
    bytes.as_chunks::<2>().0.iter().map(|b| u16::from_be_bytes(*b)).collect()
}

/// The called bases cleaned up for a document: upper case, and anything that is not a letter
/// becomes N, so an odd call never breaks the alphabet.
fn clean_calls(calls: &[u8]) -> Vec<u8> {
    calls.iter().map(|&b| if b.is_ascii_alphabetic() { b.to_ascii_uppercase() } else { b'N' }).collect()
}

/// A read as a document: linear DNA with the trace attached, trimmed by quality.
fn read_document(name: &str, calls: Vec<u8>, mut trace: Trace, description: String) -> Result<Document> {
    if calls.is_empty() {
        return Err(parse_err("the trace holds no called bases"));
    }
    // Every per-base list must match the bases, or it means nothing.
    if !trace.quality.is_empty() && trace.quality.len() != calls.len() {
        trace.quality.clear();
    }
    if !trace.peaks.is_empty() && trace.peaks.len() != calls.len() {
        trace.peaks.clear();
    }
    trace.trimmed = trace.trim(calls.len(), Trace::TRIM_CUTOFF);
    let mut doc = Document::new_dna(name, calls, Topology::Linear);
    doc.meta.description = description;
    doc.trace = Some(trace);
    Ok(doc)
}

// ---------------------------------------------------------------------------------------------
// ABIF

/// One entry of an ABIF directory: a tag name and number, and where its data sits.
struct Entry {
    name: [u8; 4],
    number: i32,
    element_type: i16,
    count: usize,
    data_size: usize,
    /// Where the data starts, or the entry's own four offset bytes when the data fits in them.
    data_offset: usize,
    inline: [u8; 4],
}

impl Entry {
    /// Read the 28-byte entry at `at`.
    fn parse(bytes: &[u8], at: usize) -> Result<Entry> {
        let raw = slice_at(bytes, at, 28)?;
        let i32_at = |o: usize| i32::from_be_bytes([raw[o], raw[o + 1], raw[o + 2], raw[o + 3]]);
        Ok(Entry {
            name: [raw[0], raw[1], raw[2], raw[3]],
            number: i32_at(4),
            element_type: i16::from_be_bytes([raw[8], raw[9]]),
            count: i32_at(12).max(0) as usize,
            data_size: i32_at(16).max(0) as usize,
            data_offset: i32_at(20).max(0) as usize,
            inline: [raw[20], raw[21], raw[22], raw[23]],
        })
    }

    /// The entry's data bytes. Data of at most four bytes lives in the entry itself.
    fn data<'a>(&'a self, bytes: &'a [u8]) -> Result<&'a [u8]> {
        if self.data_size <= 4 { Ok(&self.inline[..self.data_size]) } else { slice_at(bytes, self.data_offset, self.data_size) }
    }
}

/// The ABIF directory: every tagged entry of the file.
struct Directory {
    entries: Vec<Entry>,
}

impl Directory {
    fn parse(bytes: &[u8]) -> Result<Directory> {
        if !is_abif(bytes) {
            return Err(parse_err("not an ABIF file"));
        }
        // The header's own entry, at byte 6, points at the directory.
        let root = Entry::parse(bytes, 6)?;
        if &root.name != b"tdir" {
            return Err(parse_err("ABIF header does not point at a directory"));
        }
        if root.count > 100_000 {
            return Err(parse_err("ABIF directory is too large to be real"));
        }
        let entries = (0..root.count).map(|ii| Entry::parse(bytes, root.data_offset + ii * 28)).collect::<Result<Vec<Entry>>>()?;
        Ok(Directory { entries })
    }

    fn entry(&self, name: &[u8; 4], number: i32) -> Option<&Entry> {
        self.entries.iter().find(|e| &e.name == name && e.number == number)
    }

    /// The data of the first of `numbers` that the file holds, for a tag.
    fn first<'a>(&'a self, bytes: &'a [u8], name: &[u8; 4], numbers: &[i32]) -> Option<&'a [u8]> {
        numbers.iter().find_map(|&n| self.entry(name, n).and_then(|e| e.data(bytes).ok()).filter(|d| !d.is_empty()))
    }

    /// A text tag: a Pascal string (its first byte is the length), a C string (ending in NUL)
    /// or plain characters, whichever the entry says it is.
    fn text(&self, bytes: &[u8], name: &[u8; 4], number: i32) -> Option<String> {
        let entry = self.entry(name, number)?;
        let data = entry.data(bytes).ok()?;
        let text = match entry.element_type {
            18 => {
                let len = (*data.first()? as usize).min(data.len().saturating_sub(1));
                data.get(1..1 + len)?
            }
            19 => data.split(|&b| b == 0).next()?,
            _ => data,
        };
        let text = String::from_utf8_lossy(text).trim().to_string();
        (!text.is_empty()).then_some(text)
    }

    /// A date tag (year, month, day) as `YYYY-MM-DD`.
    fn date(&self, bytes: &[u8], name: &[u8; 4], number: i32) -> Option<String> {
        let data = self.entry(name, number)?.data(bytes).ok()?;
        if data.len() < 4 {
            return None;
        }
        let year = i16::from_be_bytes([data[0], data[1]]);
        Some(format!("{year:04}-{:02}-{:02}", data[2], data[3]))
    }

    /// A time tag (hour, minute, second) as `HH:MM`.
    fn time(&self, bytes: &[u8], name: &[u8; 4], number: i32) -> Option<String> {
        let data = self.entry(name, number)?.data(bytes).ok()?;
        if data.len() < 2 {
            return None;
        }
        Some(format!("{:02}:{:02}", data[0], data[1]))
    }
}

/// Read an ABIF (`.ab1`) file as a document. The bases are the final calls (`PBAS2`, which an
/// editor may have changed, or else `PBAS1`), with their qualities (`PCON`) and peak positions
/// (`PLOC`); the four processed traces (`DATA9` to `DATA12`) are put in A, C, G, T order as
/// the dye order (`FWO_`) says.
pub fn read_abif(bytes: &[u8]) -> Result<Document> {
    let dir = Directory::parse(bytes)?;
    let calls = dir.first(bytes, b"PBAS", &[2, 1]).map(clean_calls).unwrap_or_default();
    let quality: Vec<u8> = dir.first(bytes, b"PCON", &[2, 1]).map(|d| d.to_vec()).unwrap_or_default();
    let peaks: Vec<u32> = dir.first(bytes, b"PLOC", &[2, 1]).map(|d| u16s(d).into_iter().map(u32::from).collect()).unwrap_or_default();

    // The dye order names which base each of the four traces belongs to.
    let order = dir.first(bytes, b"FWO_", &[1]).filter(|d| d.len() >= 4).map(|d| [d[0], d[1], d[2], d[3]]).unwrap_or(*b"GATC");
    let mut channels: [Vec<u16>; 4] = Default::default();
    for (k, &base) in order.iter().enumerate() {
        let Some(slot) = Trace::channel_of(base) else { continue };
        if let Some(data) = dir.first(bytes, b"DATA", &[9 + k as i32]) {
            channels[slot] = u16s(data);
        }
    }

    // Who, what and when, for the description.
    let sample = dir.text(bytes, b"SMPL", 1);
    let instrument = dir.text(bytes, b"MCHN", 1).or_else(|| dir.text(bytes, b"MODL", 1).map(|m| format!("ABI {m}")));
    let run = match (dir.date(bytes, b"RUND", 1), dir.time(bytes, b"RUNT", 1)) {
        (Some(date), Some(time)) => Some(format!("{date} {time}")),
        (Some(date), None) => Some(date),
        _ => None,
    };
    let mut parts = vec!["Sanger read".to_string()];
    if let Some(s) = &sample {
        parts.push(format!("sample {s}"));
    }
    if let Some(i) = &instrument {
        parts.push(i.clone());
    }
    if let Some(r) = &run {
        parts.push(format!("run {r}"));
    }
    let name = sample.clone().unwrap_or_else(|| "read".to_string());
    let mut doc = read_document(&name, calls, Trace { quality, peaks, channels, ..Trace::default() }, parts.join(", "))?;
    doc.meta.created = run;
    Ok(doc)
}

// ---------------------------------------------------------------------------------------------
// SCF

/// Undo SCF version 3's delta coding of a channel: the file stores second differences, so two
/// running sums give the samples back. The sums wrap, as the encoder's did.
fn undelta(samples: &mut [u16]) {
    for _ in 0..2 {
        let mut previous: u16 = 0;
        for sample in samples.iter_mut() {
            *sample = sample.wrapping_add(previous);
            previous = *sample;
        }
    }
}

/// Read an SCF (`.scf`) file as a document, versions 2 and 3.
pub fn read_scf(bytes: &[u8]) -> Result<Document> {
    if !is_scf(bytes) {
        return Err(parse_err("not an SCF file"));
    }
    let samples = u32_at(bytes, 4)? as usize;
    let samples_offset = u32_at(bytes, 8)? as usize;
    let bases = u32_at(bytes, 12)? as usize;
    let bases_offset = u32_at(bytes, 24)? as usize;
    let comments_size = u32_at(bytes, 28)? as usize;
    let comments_offset = u32_at(bytes, 32)? as usize;
    let version = String::from_utf8_lossy(slice_at(bytes, 36, 4)?).trim_end_matches('\0').to_string();
    let sample_size = u32_at(bytes, 40)? as usize;
    let major = version.chars().next().and_then(|c| c.to_digit(10)).unwrap_or(0);
    if !(2..=3).contains(&major) {
        return Err(Error::Unsupported(format!("SCF version {version} is not supported (versions 2 and 3 are)")));
    }
    if !(1..=2).contains(&sample_size) {
        return Err(parse_err(format!("SCF sample size {sample_size} is not 1 or 2 bytes")));
    }
    if bases > 10_000_000 || samples > 100_000_000 {
        return Err(parse_err("SCF header counts are too large to be real"));
    }

    // The samples: one value per sample per dye, read as the version lays them out.
    let read_sample =
        |at: usize| -> Result<u16> { if sample_size == 1 { bytes.get(at).map(|&b| u16::from(b)).ok_or_else(too_short) } else { u16_at(bytes, at) } };
    let mut channels: [Vec<u16>; 4] = Default::default();
    if major >= 3 {
        // Version 3: all A samples, then C, G and T, each channel delta coded.
        for (k, channel) in channels.iter_mut().enumerate() {
            let start = samples_offset + k * samples * sample_size;
            *channel = (0..samples).map(|ii| read_sample(start + ii * sample_size)).collect::<Result<Vec<u16>>>()?;
            undelta(channel);
        }
    } else {
        // Version 2: the four dyes interleaved sample by sample, as they are.
        for ii in 0..samples {
            for (k, channel) in channels.iter_mut().enumerate() {
                channel.push(read_sample(samples_offset + (ii * 4 + k) * sample_size)?);
            }
        }
    }

    // The bases: each call with its peak and the probability of each of the four bases.
    let mut calls = Vec::with_capacity(bases);
    let mut peaks = Vec::with_capacity(bases);
    let mut quality = Vec::with_capacity(bases);
    let probability_of = |probs: [u8; 4], call: u8| match Trace::channel_of(call) {
        Some(k) => probs[k],
        None => probs.into_iter().max().unwrap_or(0),
    };
    if major >= 3 {
        let peaks_at = bases_offset;
        let probs_at = peaks_at + bases * 4;
        let calls_at = probs_at + bases * 4;
        for ii in 0..bases {
            let call = *bytes.get(calls_at + ii).ok_or_else(too_short)?;
            let probs = [0, 1, 2, 3].map(|k| bytes.get(probs_at + k * bases + ii).copied().unwrap_or(0));
            calls.push(call);
            peaks.push(u32_at(bytes, peaks_at + ii * 4)?);
            quality.push(probability_of(probs, call));
        }
    } else {
        for ii in 0..bases {
            let record = slice_at(bytes, bases_offset + ii * 12, 12)?;
            let call = record[8];
            calls.push(call);
            peaks.push(u32::from_be_bytes([record[0], record[1], record[2], record[3]]));
            quality.push(probability_of([record[4], record[5], record[6], record[7]], call));
        }
    }

    // The comments: `KEY=value` lines naming the machine, the sample and the date.
    let comments = slice_at(bytes, comments_offset, comments_size).map(|c| String::from_utf8_lossy(c).into_owned()).unwrap_or_default();
    let comment = |key: &str| -> Option<String> {
        comments
            .lines()
            .find_map(|line| line.trim_end_matches('\0').strip_prefix(key).and_then(|rest| rest.strip_prefix('=')).map(|v| v.trim().to_string()))
            .filter(|v| !v.is_empty())
    };
    let mut parts = vec![format!("Sanger read (SCF {version})")];
    if let Some(name) = comment("NAME") {
        parts.push(format!("sample {name}"));
    }
    if let Some(machine) = comment("MACH") {
        parts.push(machine);
    }
    if let Some(date) = comment("DATE") {
        parts.push(format!("run {date}"));
    }
    let name = comment("NAME").unwrap_or_else(|| "read".to_string());
    read_document(&name, clean_calls(&calls), Trace { quality, peaks, channels, ..Trace::default() }, parts.join(", "))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One tag of a test ABIF file: name, number, element type and data.
    type Tag<'a> = (&'a [u8; 4], i32, i16, Vec<u8>);

    /// Build an ABIF file holding the given tags.
    fn abif(tags: &[Tag]) -> Vec<u8> {
        let mut out = b"ABIF".to_vec();
        out.extend_from_slice(&101u16.to_be_bytes());
        // The data of each tag follows the header entry; the directory comes last.
        let mut entries = Vec::new();
        let mut body: Vec<u8> = Vec::new();
        let header_len = 6 + 28;
        for (name, number, kind, data) in tags {
            let size: usize = if *kind == 4 { 2 } else { 1 };
            let count = data.len() / size;
            let (offset, inline) = if data.len() <= 4 {
                let mut inline = [0u8; 4];
                inline[..data.len()].copy_from_slice(data);
                (0usize, Some(inline))
            } else {
                let at = header_len + body.len();
                body.extend_from_slice(data);
                (at, None)
            };
            entries.push((**name, *number, *kind, size as i16, count as i32, data.len() as i32, offset, inline));
        }
        let dir_at = header_len + body.len();
        let entry_bytes = |name: [u8; 4], number: i32, kind: i16, size: i16, count: i32, data_size: i32, offset: usize, inline: Option<[u8; 4]>| {
            let mut e = Vec::new();
            e.extend_from_slice(&name);
            e.extend_from_slice(&number.to_be_bytes());
            e.extend_from_slice(&kind.to_be_bytes());
            e.extend_from_slice(&size.to_be_bytes());
            e.extend_from_slice(&count.to_be_bytes());
            e.extend_from_slice(&data_size.to_be_bytes());
            match inline {
                Some(bytes) => e.extend_from_slice(&bytes),
                None => e.extend_from_slice(&(offset as i32).to_be_bytes()),
            }
            e.extend_from_slice(&0i32.to_be_bytes());
            e
        };
        out.extend(entry_bytes(*b"tdir", 1, 1023, 28, entries.len() as i32, (entries.len() * 28) as i32, dir_at, None));
        out.extend(body);
        for (name, number, kind, size, count, data_size, offset, inline) in entries {
            out.extend(entry_bytes(name, number, kind, size, count, data_size, offset, inline));
        }
        out
    }

    fn shorts(values: &[u16]) -> Vec<u8> {
        values.iter().flat_map(|v| v.to_be_bytes()).collect()
    }

    #[test]
    fn abif_reads_calls_qualities_peaks_and_traces() {
        let bytes = abif(&[
            (b"PBAS", 1, 2, b"ACGTNacgt".to_vec()),
            (b"PBAS", 2, 2, b"ACGTTACGT".to_vec()),
            (b"PCON", 2, 1, vec![40, 40, 30, 20, 2, 30, 40, 40, 40]),
            (b"PLOC", 2, 4, shorts(&[3, 8, 13, 18, 23, 28, 33, 38, 43])),
            (b"FWO_", 1, 2, b"GATC".to_vec()),
            (b"DATA", 9, 4, shorts(&[1; 50])),
            (b"DATA", 10, 4, shorts(&[2; 50])),
            (b"DATA", 11, 4, shorts(&[3; 50])),
            (b"DATA", 12, 4, shorts(&[4; 50])),
            (b"SMPL", 1, 18, b"\x05well1".to_vec()),
            (b"RUND", 1, 10, vec![0x07, 0xea, 3, 9]),
            (b"RUNT", 1, 11, vec![14, 5, 0, 0]),
        ]);
        assert!(is_abif(&bytes));
        let doc = read_abif(&bytes).unwrap();
        // The edited calls (PBAS2) win over the original ones.
        assert_eq!(doc.seq, b"ACGTTACGT");
        assert_eq!(doc.name, "well1");
        let trace = doc.trace.as_ref().unwrap();
        assert_eq!(trace.quality, vec![40, 40, 30, 20, 2, 30, 40, 40, 40]);
        assert_eq!(trace.peaks, vec![3, 8, 13, 18, 23, 28, 33, 38, 43]);
        // GATC order: DATA9 is G, DATA10 A, DATA11 T, DATA12 C.
        assert_eq!(trace.channels[0][0], 2, "A");
        assert_eq!(trace.channels[1][0], 4, "C");
        assert_eq!(trace.channels[2][0], 1, "G");
        assert_eq!(trace.channels[3][0], 3, "T");
        assert_eq!(doc.meta.created.as_deref(), Some("2026-03-09 14:05"));
        assert!(doc.meta.description.contains("sample well1"));
    }

    #[test]
    fn abif_without_calls_is_an_error() {
        let bytes = abif(&[(b"DATA", 9, 4, shorts(&[1; 10]))]);
        assert!(read_abif(&bytes).is_err());
        assert!(read_abif(b"ABIF\x00\x65 short").is_err());
    }

    /// Build an SCF file of the given version from calls, probabilities and samples.
    fn scf(version: &str, calls: &[u8], quality: &[u8], peaks: &[u32], samples: [&[u16]; 4]) -> Vec<u8> {
        let n_samples = samples[0].len();
        let mut body = Vec::new();
        if version.starts_with('3') {
            for channel in samples {
                // Second differences, as the encoder writes them.
                let mut previous = 0u16;
                let first: Vec<u16> = channel
                    .iter()
                    .map(|&s| {
                        let d = s.wrapping_sub(previous);
                        previous = s;
                        d
                    })
                    .collect();
                previous = 0;
                let mut deltas: Vec<u16> = Vec::new();
                for d in first {
                    deltas.push(d.wrapping_sub(previous));
                    previous = d;
                }
                body.extend(shorts(&deltas));
            }
        } else {
            for ii in 0..n_samples {
                for channel in &samples {
                    body.extend_from_slice(&channel[ii].to_be_bytes());
                }
            }
        }
        let bases_offset = 128 + body.len();
        let prob = |call: u8, q: u8| -> [u8; 4] {
            let mut p = [0u8; 4];
            if let Some(k) = Trace::channel_of(call) {
                p[k] = q;
            }
            p
        };
        if version.starts_with('3') {
            for &p in peaks {
                body.extend_from_slice(&p.to_be_bytes());
            }
            for k in 0..4 {
                for (ii, &c) in calls.iter().enumerate() {
                    body.push(prob(c, quality[ii])[k]);
                }
            }
            body.extend_from_slice(calls);
            body.extend(std::iter::repeat_n(0u8, 3 * calls.len()));
        } else {
            for (ii, &c) in calls.iter().enumerate() {
                body.extend_from_slice(&peaks[ii].to_be_bytes());
                body.extend_from_slice(&prob(c, quality[ii]));
                body.push(c);
                body.extend_from_slice(&[0, 0, 0]);
            }
        }
        let comments = b"NAME=sampleX\nMACH=tester\n\0";
        let comments_offset = 128 + body.len();
        body.extend_from_slice(comments);
        let mut out = b".scf".to_vec();
        for value in [n_samples as u32, 128, calls.len() as u32, 0, 0, bases_offset as u32, comments.len() as u32, comments_offset as u32] {
            out.extend_from_slice(&value.to_be_bytes());
        }
        out.extend_from_slice(version.as_bytes());
        out.extend_from_slice(&2u32.to_be_bytes());
        out.extend(std::iter::repeat_n(0u8, 128 - out.len()));
        out.extend(body);
        out
    }

    #[test]
    fn scf_versions_two_and_three_read_alike() {
        let calls = b"ACGTACGTAC";
        let quality = [30u8, 35, 40, 40, 40, 40, 40, 35, 30, 10];
        let peaks: Vec<u32> = (0..10).map(|ii| ii * 5 + 2).collect();
        let a: Vec<u16> = (0..60).map(|ii| (ii * 7 % 100) as u16).collect();
        let c: Vec<u16> = (0..60).map(|ii| (ii * 3 % 50) as u16).collect();
        let g: Vec<u16> = (0..60).map(|ii| (ii * 11 % 90) as u16).collect();
        let t: Vec<u16> = (0..60).map(|ii| (ii * 13 % 70) as u16).collect();
        for version in ["3.00", "2.00"] {
            let bytes = scf(version, calls, &quality, &peaks, [&a, &c, &g, &t]);
            assert!(is_scf(&bytes));
            let doc = read_scf(&bytes).unwrap_or_else(|e| panic!("version {version}: {e}"));
            assert_eq!(doc.seq, calls, "version {version}");
            assert_eq!(doc.name, "sampleX");
            let trace = doc.trace.as_ref().unwrap();
            assert_eq!(trace.quality, quality);
            assert_eq!(trace.peaks, peaks);
            assert_eq!(trace.channels, [a.clone(), c.clone(), g.clone(), t.clone()], "version {version}");
            assert!(doc.meta.description.contains("tester"));
        }
    }

    #[test]
    fn scf_of_another_version_is_refused() {
        let mut bytes = scf("3.00", b"ACGT", &[20; 4], &[1, 2, 3, 4], [&[1, 2], &[3, 4], &[5, 6], &[7, 8]]);
        bytes[36..40].copy_from_slice(b"1.00");
        assert!(matches!(read_scf(&bytes), Err(Error::Unsupported(_))));
    }
}
