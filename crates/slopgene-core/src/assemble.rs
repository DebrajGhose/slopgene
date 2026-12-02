//! Contigs from overlapping reads.
//!
//! A plasmid is usually read in pieces: a forward Sanger read from one primer, a reverse read
//! from another, and often a few more to cover the middle. Each read alone is a few hundred
//! bases of a much longer molecule. This module lays overlapping reads over one another and
//! builds the one sequence they agree on, so the whole stretch can be compared with a map in a
//! single alignment instead of one read at a time.
//!
//! The reads are laid out against a growing consensus with [`crate::align::align_read`], which
//! already finds a read's orientation and aligns through indels, so a read that comes back
//! reverse-complemented falls into place without being turned round by hand. Every base of a
//! read is placed through that alignment, column by column, rather than by one offset for the
//! whole read: a single offset holds only until the first indel, after which it puts every
//! later base in the wrong column.
//!
//! Each base of the consensus is then settled by a vote among the reads that cover it, weighted
//! by the quality the sequencer gave each call, so a base read well once outweighs the same base
//! read poorly twice. Where the reads disagree, the disagreement is kept and reported rather
//! than hidden, because a real difference between two reads of the same template is exactly
//! what a person needs to look at.
//!
//! The first read lays the backbone and the others are placed against it. A read that carries
//! bases the consensus does not have, which for Sanger reads is nearly always a slipped call in
//! a homopolymer, contributes its other bases and those are counted in [`PlacedRead::dropped`]
//! rather than lengthening the contig. What this is not: it assembles a handful of reads of one
//! molecule, which is what a cloning lab has. It is not a short-read genome assembler.

use crate::align::{self, Alignment};
use crate::alphabet;
use crate::error::{Error, Result};
use crate::model::{Document, Topology, Trace};
use crate::search;
use crate::span::Span;

/// The quality given to a read that carries none, such as one read from a FASTA file. Phred 20
/// is one error in a hundred, which is a fair guess for a base somebody kept in a file without
/// its trace, and it lets such a read vote without drowning out a read that has real qualities.
pub const ASSUMED_QUALITY: u8 = 20;

/// The most reads one assembly takes. A lab reads a plasmid with a handful of primers, and the
/// layout compares every read with the growing consensus on every round, so a far larger pile
/// is both unlike the work and slow.
pub const MAX_READS: usize = 200;

/// The highest Phred quality a consensus base is given, as the FASTQ and SCF formats cap it.
const MAX_CONSENSUS_QUALITY: u8 = 93;

/// How to assemble.
#[derive(Clone, Debug)]
pub struct AssembleOptions {
    /// The least a read must overlap the contig, in aligned columns, before it joins. An
    /// overlap shorter than [`align::SEED_LEN`] cannot be found at all, so a smaller number
    /// here is raised to that (see [`least_overlap`]).
    pub min_overlap: usize,
    /// The least of that overlap that must match, from 0 to 1.
    pub min_identity: f64,
    /// Leave each read's poor ends out, as quality trimming judges them.
    pub trim: bool,
    /// A name for the contig. The first read's name with " contig" after it when empty.
    pub name: String,
    /// Close a contig whose two ends overlap into a circle. Off by default, because a terminal
    /// repeat is not always an origin, so the overlap is reported either way and the choice of
    /// what it means is left to the person who knows the molecule.
    pub close_circles: bool,
}

impl Default for AssembleOptions {
    fn default() -> Self {
        // Twenty-five bases is long enough that an overlap is not chance, and short enough for
        // two Sanger reads that barely meet. Nine in ten matching is loose enough for the poor
        // bases either side of a good stretch and tight enough to refuse an unrelated read.
        AssembleOptions { min_overlap: 25, min_identity: 0.9, trim: true, name: String::new(), close_circles: false }
    }
}

/// Where one read ended up in a contig.
#[derive(Clone, Debug, PartialEq)]
pub struct PlacedRead {
    pub name: String,
    /// The contig bases this read covers, 0-based and half-open.
    pub span: Span,
    /// The read came in on the other strand and was turned round to lie on the contig.
    pub reverse: bool,
    /// The bases of the read that were used, as positions in the read as it was given.
    pub used: Span,
    /// How much of the overlap matched the consensus as it stood when the read joined, 0 to 1.
    /// The first read has nothing to match, so it is 1.
    pub identity: f64,
    /// Bases this read has that the consensus does not, which were left out of the contig.
    pub dropped: usize,
}

/// A place where the reads covering one base did not all say the same thing.
#[derive(Clone, Debug, PartialEq)]
pub struct Disagreement {
    /// The contig base, 0-based.
    pub at: usize,
    /// What the consensus settled on.
    pub consensus: u8,
    /// Each base the reads gave, with how many reads gave it and their qualities added up,
    /// commonest first.
    pub votes: Vec<(u8, usize, u32)>,
}

impl Disagreement {
    /// The disagreement in words, 1-based as people count bases.
    pub fn describe(&self) -> String {
        let said: Vec<String> =
            self.votes.iter().map(|(base, count, _)| format!("{count} read{} say {}", if *count == 1 { "" } else { "s" }, *base as char)).collect();
        format!("base {}: {} ({} wins)", self.at + 1, said.join(", "), self.consensus as char)
    }
}

/// One contig and the reads that made it.
#[derive(Clone, Debug)]
pub struct Contig {
    /// The consensus as a document, linear, with the quality of each base in its trace.
    pub doc: Document,
    pub reads: Vec<PlacedRead>,
    /// How many reads cover each base of the consensus.
    pub depth: Vec<u16>,
    pub disagreements: Vec<Disagreement>,
    /// How many bases of the contig's start repeat at its end, when they do. Reads that run
    /// right round a circular molecule meet themselves, and a contig laid out in a line then
    /// carries that join twice. The molecule is this much shorter than the contig, and
    /// `close_circles` closes it instead of reporting it.
    pub circular_overlap: Option<usize>,
}

impl Contig {
    /// The stretch covered by more than one read, which is where the reads checked each other.
    pub fn overlapped(&self) -> usize {
        self.depth.iter().filter(|&&d| d > 1).count()
    }

    /// The contig in one line, for a report.
    pub fn summary(&self) -> String {
        let n = self.reads.len();
        let mut words = format!("{} bp from {n} read{}", self.doc.len(), if n == 1 { "" } else { "s" });
        if self.overlapped() > 0 {
            words.push_str(&format!(", {} bp read more than once", self.overlapped()));
        }
        match self.disagreements.len() {
            0 if n > 1 => words.push_str(", the reads agree throughout"),
            0 => {}
            1 => words.push_str(", 1 base the reads disagree on"),
            many => words.push_str(&format!(", {many} bases the reads disagree on")),
        }
        if self.doc.is_circular() {
            words.push_str(", closed into a circle");
        } else if let Some(overlap) = self.circular_overlap {
            words.push_str(&format!(
                ". Its first {overlap} bases repeat at its end, so the molecule is a {} bp circle read right round; close it to get that",
                self.doc.len() - overlap
            ));
        }
        words
    }
}

/// What came of an assembly.
#[derive(Clone, Debug)]
pub struct Assembly {
    /// The contigs built, longest first.
    pub contigs: Vec<Contig>,
    /// Reads that overlapped nothing else, by name.
    pub unplaced: Vec<String>,
}

/// One read as the layout holds it: what it says at each place along the contig.
#[derive(Clone)]
struct Piece {
    name: String,
    /// A base and its quality at one place on the contig, in order. The places are absolute
    /// and may be negative while a read reaches back past where the first read started; the
    /// whole layout is shifted to zero once it is finished.
    cells: Vec<(i64, u8, u8)>,
    reverse: bool,
    identity: f64,
    used: Span,
    dropped: usize,
}

impl Piece {
    fn first(&self) -> i64 {
        self.cells.first().map(|&(at, _, _)| at).unwrap_or(0)
    }

    fn last(&self) -> i64 {
        self.cells.last().map(|&(at, _, _)| at).unwrap_or(0)
    }
}

/// A read ready to be laid out: its bases, their qualities, and the stretch of the file's read
/// they came from.
struct Ready {
    name: String,
    bases: Vec<u8>,
    quality: Vec<u8>,
    used: Span,
}

/// The bases and qualities of a read, trimmed by quality when asked for, with the stretch of
/// the read they came from. A read with no trace keeps all of its bases.
fn prepare(doc: &Document, trim: bool) -> Ready {
    let whole = Span::new(0, doc.len());
    let used = if trim { doc.usable() } else { whole };
    let bases = alphabet::upper(&doc.subseq(used));
    // The quality of each base kept, or an assumed one for a read that carries none.
    let quality = match doc.trace.as_ref().filter(|t| t.has_quality(doc.len())) {
        Some(trace) => trace.quality[used.start.min(trace.quality.len())..used.end.min(trace.quality.len())].to_vec(),
        None => Vec::new(),
    };
    let quality = if quality.len() == bases.len() { quality } else { vec![ASSUMED_QUALITY; bases.len()] };
    Ready { name: doc.name.clone(), bases, quality, used }
}

/// Which of A, C, G and T a base is, or `None` for anything else.
fn index_of(base: u8) -> Option<usize> {
    match base.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' | b'U' => Some(3),
        _ => None,
    }
}

/// The consensus of the pieces laid out so far, with the quality and depth of each base, and
/// the place the first base sits at.
///
/// Each base is settled by adding up the quality of every read that calls it, so one good read
/// outweighs two poor ones. The quality of the consensus base is what the reads agreeing on it
/// add up to, less what the reads against it add up to, which is how a base read the same way
/// twice comes out better than a base read once.
fn consensus(pieces: &[Piece]) -> (Vec<u8>, Vec<u8>, Vec<u16>, Vec<Disagreement>, i64) {
    let Some(first) = pieces.iter().filter(|p| !p.cells.is_empty()).map(Piece::first).min() else {
        return (Vec::new(), Vec::new(), Vec::new(), Vec::new(), 0);
    };
    let last = pieces.iter().filter(|p| !p.cells.is_empty()).map(Piece::last).max().unwrap_or(first);
    let len = (last - first + 1).max(0) as usize;
    // The votes at each place: the quality each of A, C, G and T was called with, and how often.
    let mut weight = vec![[0u32; 4]; len];
    let mut count = vec![[0usize; 4]; len];
    let mut depth = vec![0u16; len];
    for piece in pieces {
        for &(at, base, quality) in &piece.cells {
            let ii = (at - first) as usize;
            if ii >= len {
                continue;
            }
            depth[ii] = depth[ii].saturating_add(1);
            let Some(channel) = index_of(base) else { continue };
            weight[ii][channel] += u32::from(quality);
            count[ii][channel] += 1;
        }
    }
    let (mut seq, mut quality, mut disagreements) = (vec![b'N'; len], vec![0u8; len], Vec::new());
    for at in 0..len {
        // The base the reads back most strongly. Nothing readable leaves an N.
        let Some(best) = (0..4).filter(|&c| count[at][c] > 0).max_by_key(|&c| (weight[at][c], count[at][c], std::cmp::Reverse(c))) else { continue };
        seq[at] = b"ACGT"[best];
        let against: u32 = (0..4).filter(|&c| c != best).map(|c| weight[at][c]).sum();
        quality[at] = u32::min(weight[at][best].saturating_sub(against), u32::from(MAX_CONSENSUS_QUALITY)) as u8;
        // Where the reads said different things, every vote is kept for the report.
        if (0..4).filter(|&c| count[at][c] > 0).count() > 1 {
            let mut votes: Vec<(u8, usize, u32)> = (0..4).filter(|&c| count[at][c] > 0).map(|c| (b"ACGT"[c], count[at][c], weight[at][c])).collect();
            votes.sort_by_key(|&(_, n, w)| (std::cmp::Reverse(n), std::cmp::Reverse(w)));
            disagreements.push(Disagreement { at, consensus: seq[at], votes });
        }
    }
    (seq, quality, depth, disagreements, first)
}

/// How well an alignment holds up over the stretch it covers: the columns, and how many match.
fn overlap_of(aln: &Alignment) -> (usize, f64) {
    let columns = aln.columns;
    let identity = if columns == 0 { 0.0 } else { aln.matches as f64 / columns as f64 };
    (columns, identity)
}

/// A read laid on the contig: what it says at each place, the stretch of the read that aligned,
/// and how many of its bases the consensus had no place for.
type Laid = (Vec<(i64, u8, u8)>, Span, usize);

/// Where every base of a read sits on the contig, read off the alignment column by column.
///
/// `origin` is the contig place that position 0 of the aligned-against consensus stands for.
/// Bases the read has that the consensus does not are left out and counted, and the read's two
/// ends, which had nothing to align against, run on from the last place that did.
fn cells_of(aln: &Alignment, bases: &[u8], quality: &[u8], origin: i64) -> Option<Laid> {
    let mut cells: Vec<(i64, u8, u8)> = Vec::with_capacity(bases.len());
    let mut dropped = 0usize;
    let (mut first_read, mut last_read) = (usize::MAX, 0usize);
    let (mut first_ref, mut last_ref) = (0i64, 0i64);
    for column in &aln.aligned {
        let Some(q) = column.read else { continue };
        if q >= bases.len() {
            return None;
        }
        match column.reference {
            Some(r) => {
                let at = origin + r as i64;
                cells.push((at, bases[q], quality.get(q).copied().unwrap_or(ASSUMED_QUALITY)));
                if first_read == usize::MAX {
                    first_read = q;
                    first_ref = at;
                }
                last_read = q;
                last_ref = at;
            }
            // A base the consensus has no place for. The contig keeps the backbone it has.
            None => dropped += 1,
        }
    }
    if first_read == usize::MAX {
        return None;
    }
    // The two ends of the read, which ran past the stretch that aligned. They follow on from
    // the last place that did align, one base at a time.
    for q in (0..first_read).rev() {
        let at = first_ref - (first_read - q) as i64;
        cells.push((at, bases[q], quality.get(q).copied().unwrap_or(ASSUMED_QUALITY)));
    }
    for (step, &base) in bases.iter().enumerate().skip(last_read + 1) {
        let at = last_ref + (step - last_read) as i64;
        cells.push((at, base, quality.get(step).copied().unwrap_or(ASSUMED_QUALITY)));
    }
    cells.sort_by_key(|&(at, _, _)| at);
    Some((cells, Span::new(first_read, last_read + 1), dropped))
}

/// How much of a contig's start repeats at its end, when enough of it does to mean the reads
/// went right round a circle. `None` when the two ends are unrelated, which is the usual case.
///
/// Reads of a plasmid meet themselves, and a layout that only ever runs in a line lays that
/// join down twice. Left unsaid, the contig looks longer than the molecule and every position
/// past the join is counted from the wrong place.
fn circular_overlap(seq: &[u8], least: usize) -> Option<usize> {
    let len = seq.len();
    let least = least.max(align::SEED_LEN);
    if len < least * 2 {
        return None;
    }
    // The contig's own first bases, looked for in its second half. Anything nearer the start
    // than that would be a repeat inside the molecule, not its two ends meeting.
    let probe_len = least.max(align::SEED_LEN).min(len / 4);
    let probe = &seq[..probe_len];
    let half = len / 2;
    let mut best = None;
    for hit in search::find_dna(&seq[half..], false, probe, probe_len / 10, false) {
        let at = half + hit.span.start;
        let overlap = len - at;
        if overlap < least || overlap > half {
            continue;
        }
        // The whole of it has to match, not just the first bases that led here.
        let differ = seq[..overlap].iter().zip(&seq[at..]).filter(|(a, b)| a != b).count();
        if differ * 20 <= overlap && best.is_none_or(|b| overlap > b) {
            best = Some(overlap);
        }
    }
    best
}

/// The overlap actually required: what was asked for, but never less than the shortest stretch
/// the aligner can find, since asking for less would promise an overlap it can never see.
pub fn least_overlap(options: &AssembleOptions) -> usize {
    options.min_overlap.max(align::SEED_LEN)
}

/// Build contigs from reads. Reads that overlap nothing are named in `unplaced`.
///
/// The longest read starts the first contig, and every other read is laid against the consensus
/// as it stands, the best fit first, until no read is left that overlaps enough. Whatever is
/// left over starts the next contig the same way, so reads of two different molecules come back
/// as two contigs rather than one wrong one.
pub fn assemble(reads: &[Document], options: &AssembleOptions) -> Result<Assembly> {
    if reads.is_empty() {
        return Err(Error::Invalid("give at least one read to assemble".into()));
    }
    if reads.len() > MAX_READS {
        return Err(Error::Invalid(format!("{} reads is more than this assembles ({MAX_READS})", reads.len())));
    }
    if let Some(wrong) = reads.iter().find(|d| !d.molecule.is_nucleic()) {
        return Err(Error::Invalid(format!("{} is not DNA, so it cannot be assembled", wrong.name)));
    }
    // Every read on its own terms first: trimmed, upper case, with a quality for each base.
    let mut waiting: Vec<Ready> = reads.iter().map(|doc| prepare(doc, options.trim)).filter(|r| !r.bases.is_empty()).collect();
    if waiting.is_empty() {
        return Err(Error::Invalid("no read has any bases left after trimming".into()));
    }
    let mut contigs = Vec::new();
    let mut unplaced = Vec::new();
    while !waiting.is_empty() {
        // The longest read seeds the contig, and of equal reads the one given first, so the
        // contig comes out on the strand of the read the person put first.
        let seed = (0..waiting.len()).max_by_key(|&ii| (waiting[ii].bases.len(), std::cmp::Reverse(ii))).unwrap_or(0);
        let start = waiting.remove(seed);
        let cells = start.bases.iter().zip(&start.quality).enumerate().map(|(ii, (&b, &q))| (ii as i64, b, q)).collect();
        let mut pieces = vec![Piece { name: start.name, cells, reverse: false, identity: 1.0, used: start.used, dropped: 0 }];
        loop {
            let (seq, _, _, _, origin) = consensus(&pieces);
            let grown = Document::new_dna("contig", seq, Topology::Linear);
            // The read that fits the consensus best, by how much of it overlaps and matches.
            let mut best: Option<(usize, Piece, usize, f64)> = None;
            for (ii, read) in waiting.iter().enumerate() {
                let Some(piece) = place(&grown, origin, read) else { continue };
                let (columns, identity) = (piece.1, piece.2);
                if columns < least_overlap(options) || identity < options.min_identity {
                    continue;
                }
                if best.as_ref().is_none_or(|(_, _, c, i)| (columns, identity) > (*c, *i)) {
                    best = Some((ii, piece.0, columns, identity));
                }
            }
            match best {
                Some((ii, piece, _, _)) => {
                    waiting.remove(ii);
                    pieces.push(piece);
                }
                None => break,
            }
        }
        contigs.push(finish(pieces, options));
    }
    // A read that joined nothing is not a contig, it is a read that did not fit, so it is
    // named instead. That only holds while something else did assemble: when no read joins
    // any other, every read is still worth handing back as it stands.
    if contigs.iter().any(|c| c.reads.len() > 1) {
        let singles: Vec<usize> = (0..contigs.len()).filter(|&ii| contigs[ii].reads.len() == 1).collect();
        for &ii in singles.iter().rev() {
            unplaced.push(contigs[ii].reads[0].name.clone());
            contigs.remove(ii);
        }
    }
    contigs.sort_by_key(|c| std::cmp::Reverse(c.doc.len()));
    unplaced.sort();
    Ok(Assembly { contigs, unplaced })
}

/// Lay one read against the consensus, turning it round when it came in on the other strand.
/// Returns the piece it became, the columns it overlapped and how much of them matched.
fn place(grown: &Document, origin: i64, read: &Ready) -> Option<(Piece, usize, f64)> {
    let first = align::align_read(grown, &read.bases, false)?;
    // A read that came in the other way round is turned to lie on the contig, so the layout and
    // the consensus only ever deal with one strand.
    let reverse = first.reverse;
    let (bases, quality) = if reverse {
        let mut flipped = read.quality.clone();
        flipped.reverse();
        (alphabet::revcomp(&read.bases), flipped)
    } else {
        (read.bases.clone(), read.quality.clone())
    };
    let aln = if reverse { align::align_read(grown, &bases, false)? } else { first };
    if aln.reverse {
        return None;
    }
    let (columns, identity) = overlap_of(&aln);
    let (cells, on_read, dropped) = cells_of(&aln, &bases, &quality, origin)?;
    // The stretch of the read as the file gave it, which runs the other way for a read that
    // was turned round.
    let length = bases.len();
    let on_file = if reverse { Span::new(length - on_read.end, length - on_read.start) } else { on_read };
    let used = Span::new(read.used.start + on_file.start, read.used.start + on_file.end);
    Some((Piece { name: read.name.clone(), cells, reverse, identity, used, dropped }, columns, identity))
}

/// Turn a finished layout into a contig: the consensus with its qualities, and where each read
/// ended up, counted from the contig's first base.
fn finish(mut pieces: Vec<Piece>, options: &AssembleOptions) -> Contig {
    let (seq, _, _, _, _) = consensus(&pieces);
    // Reads that went right round a circle meet themselves, which shows up as the contig's
    // start repeating at its end. Closing it folds every read back onto one turn of the
    // circle, so the bases either side of the join are voted on together like any others.
    let repeat = circular_overlap(&seq, options.min_overlap);
    let mut closed = false;
    if let (Some(overlap), true) = (repeat, options.close_circles) {
        let round = seq.len() - overlap;
        if round > 0 {
            let first = pieces.iter().filter(|p| !p.cells.is_empty()).map(Piece::first).min().unwrap_or(0);
            for piece in &mut pieces {
                for cell in &mut piece.cells {
                    cell.0 = (cell.0 - first).rem_euclid(round as i64);
                }
                piece.cells.sort_by_key(|&(at, _, _)| at);
            }
            closed = true;
        }
    }
    let (seq, quality, depth, disagreements, start) = consensus(&pieces);
    let name = if options.name.is_empty() { format!("{} contig", pieces[0].name) } else { options.name.clone() };
    let mut doc = Document::new_dna(name, seq, if closed { Topology::Circular } else { Topology::Linear });
    // The consensus carries its own qualities, so it can be trimmed, drawn and aligned like a read.
    let len = doc.len();
    let mut trace = Trace { quality, peaks: Vec::new(), channels: std::array::from_fn(|_| Vec::new()), trimmed: Span::new(0, len) };
    trace.trimmed = trace.trim(len, Trace::TRIM_CUTOFF);
    doc.trace = Some(trace);
    let mut reads: Vec<PlacedRead> = pieces
        .iter()
        .filter(|p| !p.cells.is_empty())
        .map(|p| {
            let (from, to) = ((p.first() - start).max(0) as usize, (p.last() - start + 1).max(0) as usize);
            PlacedRead { name: p.name.clone(), span: Span::new(from, to.min(len)), reverse: p.reverse, used: p.used, identity: p.identity, dropped: p.dropped }
        })
        .collect();
    reads.sort_by_key(|r| (r.span.start, r.span.end));
    Contig { doc, reads, depth, disagreements, circular_overlap: if closed { None } else { repeat } }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A made-up template to read pieces of.
    fn template(len: usize) -> Vec<u8> {
        let mut x = 7u64;
        (0..len)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    /// A read of `bases` with one quality throughout, optionally reverse-complemented.
    fn read(name: &str, bases: &[u8], quality: u8, reverse: bool) -> Document {
        let seq = if reverse { alphabet::revcomp(bases) } else { bases.to_vec() };
        let n = seq.len();
        let mut doc = Document::new_dna(name, seq, Topology::Linear);
        doc.trace = Some(Trace { quality: vec![quality; n], peaks: Vec::new(), channels: std::array::from_fn(|_| Vec::new()), trimmed: Span::new(0, n) });
        doc
    }

    #[test]
    fn two_reads_that_overlap_make_one_contig() {
        // A forward read of the start and a reverse read of the end, overlapping in the middle.
        let dna = template(900);
        let forward = read("fwd", &dna[0..500], 40, false);
        let reverse = read("rev", &dna[400..900], 40, true);
        let made = assemble(&[forward, reverse], &AssembleOptions::default()).unwrap();
        assert_eq!(made.unplaced, Vec::<String>::new());
        assert_eq!(made.contigs.len(), 1);
        let contig = &made.contigs[0];
        assert_eq!(contig.doc.seq, dna, "the contig is the whole template");
        assert_eq!(contig.disagreements, Vec::new(), "two clean reads agree throughout");
        assert_eq!(contig.overlapped(), 100, "they overlap over the hundred bases they share");
        // The reverse read is recorded as having come in the other way round.
        let names: Vec<(&str, bool)> = contig.reads.iter().map(|r| (r.name.as_str(), r.reverse)).collect();
        assert_eq!(names, vec![("fwd", false), ("rev", true)]);
        assert_eq!(contig.reads[0].span, Span::new(0, 500));
        assert_eq!(contig.reads[1].span, Span::new(400, 900));
        // The consensus carries a quality per base, higher where both reads cover it.
        let quality = &contig.doc.trace.as_ref().unwrap().quality;
        assert_eq!(quality.len(), 900);
        assert!(quality[450] > quality[50], "a base both reads called is better than one only read once");
    }

    #[test]
    fn an_indel_in_one_read_does_not_shift_everything_after_it() {
        // One read has a base the other does not, a third of the way along their overlap. A
        // layout that placed each read by a single offset would put every base after it in the
        // wrong column, and the two reads would then disagree almost everywhere.
        let dna = template(800);
        let mut slipped = dna[300..800].to_vec();
        slipped.insert(100, b'A');
        // The clean read is the longer, so it seeds the contig and lays the backbone.
        let made = assemble(&[read("clean", &dna[0..600], 40, false), read("slipped", &slipped, 30, false)], &AssembleOptions::default()).unwrap();
        let contig = &made.contigs[0];
        assert_eq!(made.unplaced, Vec::<String>::new());
        // The telling number. Placing each read by one offset would misplace every base after
        // the inserted one, and the two reads would then disagree over most of their overlap.
        assert!(contig.disagreements.len() < 5, "the two reads still agree: {:?}", contig.disagreements.iter().map(|d| d.describe()).collect::<Vec<_>>());
        assert!(contig.doc.seq.starts_with(&dna[0..600]), "the seeding read lays the backbone");
        assert_eq!(contig.reads.iter().find(|r| r.name == "slipped").map(|r| r.dropped), Some(1), "the extra base is left out and counted");
        assert!(contig.doc.len().abs_diff(800) <= 1, "the contig is the molecule, give or take the slipped base: {}", contig.doc.len());
    }

    #[test]
    fn the_better_read_wins_a_disagreement_and_it_is_reported() {
        let dna = template(600);
        let mut good = dna[0..400].to_vec();
        let mut poor = dna[200..600].to_vec();
        // The two reads differ at one base of their overlap: the good read says the template's
        // base, the poor one says something else.
        good[300] = b'A';
        poor[100] = b'C';
        let contig = &assemble(&[read("good", &good, 40, false), read("poor", &poor, 8, false)], &AssembleOptions::default()).unwrap().contigs[0];
        assert_eq!(contig.doc.seq[300], b'A', "the base called with the better quality wins");
        assert_eq!(contig.disagreements.len(), 1);
        let said = &contig.disagreements[0];
        assert_eq!((said.at, said.consensus), (300, b'A'));
        assert!(said.describe().contains("base 301"), "{}", said.describe());
        assert!(said.votes.iter().any(|&(base, count, _)| base == b'C' && count == 1), "the losing read is kept in the report");
    }

    #[test]
    fn reads_of_two_molecules_come_back_as_two_contigs() {
        let one = template(500);
        let two: Vec<u8> = template(500).iter().rev().copied().collect();
        let reads = [
            read("a1", &one[0..300], 40, false),
            read("a2", &one[200..500], 40, false),
            read("b1", &two[0..300], 40, false),
            read("b2", &two[200..500], 40, false),
        ];
        let made = assemble(&reads, &AssembleOptions::default()).unwrap();
        assert_eq!(made.contigs.len(), 2, "one contig per molecule");
        assert!(made.contigs.iter().all(|c| c.doc.len() == 500 && c.reads.len() == 2));
        assert_eq!(made.unplaced, Vec::<String>::new());
    }

    #[test]
    fn a_read_that_overlaps_nothing_is_left_out_and_named() {
        let dna = template(600);
        let stranger = template(400).iter().map(|b| if *b == b'A' { b'T' } else { *b }).collect::<Vec<u8>>();
        let reads = [read("fwd", &dna[0..350], 40, false), read("rev", &dna[250..600], 40, false), read("stranger", &stranger, 40, false)];
        let made = assemble(&reads, &AssembleOptions::default()).unwrap();
        assert_eq!(made.contigs.len(), 1);
        assert_eq!(made.unplaced, vec!["stranger".to_string()]);
    }

    #[test]
    fn reads_too_short_an_overlap_do_not_join() {
        let dna = template(600);
        // The two reads share twenty bases, under the default of twenty-five.
        let pair = || [read("fwd", &dna[0..300], 40, false), read("rev", &dna[280..600], 40, false)];
        let made = assemble(&pair(), &AssembleOptions::default()).unwrap();
        assert_eq!(made.contigs.len(), 2, "neither read joins the other, so each stands alone");
        assert!(made.contigs.iter().all(|c| c.reads.len() == 1));
        // Asking for less joins them.
        let made = assemble(&pair(), &AssembleOptions { min_overlap: 18, ..AssembleOptions::default() }).unwrap();
        assert_eq!(made.unplaced, Vec::<String>::new());
        assert_eq!(made.contigs[0].doc.seq, dna);
        // Asking for less than the aligner can see is raised to what it can: an overlap of a
        // few bases is invisible however small a number is passed in.
        let tiny = AssembleOptions { min_overlap: 2, ..AssembleOptions::default() };
        assert_eq!(least_overlap(&tiny), align::SEED_LEN);
        let barely = [read("fwd", &dna[0..300], 40, false), read("rev", &dna[295..600], 40, false)];
        assert_eq!(assemble(&barely, &tiny).unwrap().contigs.len(), 2, "a five-base overlap cannot be found");
    }

    #[test]
    fn poor_ends_are_trimmed_off_before_the_reads_are_laid_out() {
        // Each read has twenty poor bases at its start that do not match the template.
        let dna = template(700);
        let mut forward = vec![b'N'; 20];
        forward.extend_from_slice(&dna[0..400]);
        let poor_start = |quality: bool| {
            let mut doc = read("fwd", &forward, 40, false);
            if let Some(trace) = doc.trace.as_mut() {
                for q in trace.quality.iter_mut().take(20) {
                    *q = 2;
                }
                if quality {
                    let n = forward.len();
                    trace.trimmed = trace.trim(n, Trace::TRIM_CUTOFF);
                }
            }
            doc
        };
        let made = assemble(&[poor_start(true), read("rev", &dna[300..700], 40, false)], &AssembleOptions::default()).unwrap();
        assert_eq!(made.contigs[0].doc.seq, dna, "the poor start is left out, so the contig is the template");
        // Without trimming the poor bases come along and hang off the front.
        let made =
            assemble(&[poor_start(false), read("rev", &dna[300..700], 40, false)], &AssembleOptions { trim: false, ..AssembleOptions::default() }).unwrap();
        assert_eq!(made.contigs[0].doc.len(), 720);
    }

    #[test]
    fn a_read_without_qualities_still_assembles() {
        let dna = template(600);
        let plain = |name: &str, bases: &[u8]| Document::new_dna(name, bases, Topology::Linear);
        let made = assemble(&[plain("fwd", &dna[0..350]), plain("rev", &dna[250..600])], &AssembleOptions::default()).unwrap();
        assert_eq!(made.contigs[0].doc.seq, dna);
        assert_eq!(made.contigs[0].reads.len(), 2);
    }

    #[test]
    fn what_cannot_be_assembled_is_refused_plainly() {
        assert!(assemble(&[], &AssembleOptions::default()).is_err());
        let protein = Document { molecule: crate::model::Molecule::Protein, ..Document::new_dna("p", b"MKV", Topology::Linear) };
        assert!(assemble(&[protein], &AssembleOptions::default()).is_err());
        let many: Vec<Document> = (0..MAX_READS + 1).map(|ii| Document::new_dna(format!("r{ii}"), b"ACGT", Topology::Linear)).collect();
        assert!(assemble(&many, &AssembleOptions::default()).is_err());
    }

    #[test]
    fn one_read_on_its_own_is_a_contig_of_one() {
        let dna = template(300);
        let made = assemble(&[read("only", &dna, 40, false)], &AssembleOptions::default()).unwrap();
        assert_eq!(made.contigs.len(), 1);
        assert_eq!(made.contigs[0].doc.seq, dna);
        assert_eq!(made.contigs[0].reads.len(), 1);
        assert!(made.contigs[0].summary().contains("1 read"), "{}", made.contigs[0].summary());
    }

    #[test]
    fn reads_right_round_a_circle_say_so_and_can_be_closed() {
        // Four reads that tile a 1,200 bp circle, one of them running through the origin, so
        // the layout meets itself. Laid out in a line the contig carries the join twice.
        let dna = template(1200);
        let at =
            |from: usize, to: usize| -> Vec<u8> { if from < to { dna[from..to].to_vec() } else { dna[from..].iter().chain(&dna[..to]).copied().collect() } };
        let reads = [read("wrap", &at(1000, 200), 40, false), read("a", &at(100, 600), 40, false), read("b", &at(500, 1100), 40, false)];
        let made = assemble(&reads, &AssembleOptions::default()).unwrap();
        let contig = &made.contigs[0];
        // Left open, the contig is longer than the molecule, and it says exactly why.
        assert!(contig.doc.len() > 1200, "the join is laid down twice: {} bp", contig.doc.len());
        let overlap = contig.circular_overlap.expect("the two ends are seen to meet");
        assert_eq!(contig.doc.len() - overlap, 1200, "the molecule is a 1,200 bp circle");
        assert!(contig.summary().contains("1200 bp circle"), "{}", contig.summary());
        assert!(!contig.doc.is_circular());
        // Closed, it is the circle itself, with the join voted on like any other base.
        let closed = assemble(&reads, &AssembleOptions { close_circles: true, ..AssembleOptions::default() }).unwrap();
        let contig = &closed.contigs[0];
        assert_eq!(contig.doc.len(), 1200, "closing folds the reads onto one turn");
        assert!(contig.doc.is_circular());
        assert_eq!(contig.circular_overlap, None);
        assert!(contig.disagreements.is_empty(), "{:?}", contig.disagreements.iter().map(|d| d.describe()).collect::<Vec<_>>());
        // The bases are the molecule's, read from wherever the layout happened to start.
        let made = &contig.doc.seq;
        let turned: Vec<u8> = dna.iter().cycle().skip(dna.iter().position(|_| true).unwrap()).take(1200).copied().collect();
        assert_eq!(made.len(), turned.len());
        assert!((0..1200).any(|shift| (0..1200).all(|ii| made[ii] == dna[(ii + shift) % 1200])), "the contig is the circle, from some starting base");
    }

    #[test]
    fn a_contig_that_is_not_a_circle_is_left_alone() {
        // Three reads of a linear molecule: nothing repeats, so nothing is closed.
        let dna = template(1400);
        let reads = [read("a", &dna[0..600], 40, false), read("b", &dna[450..1000], 40, false), read("c", &dna[850..1400], 40, false)];
        let made = assemble(&reads, &AssembleOptions { close_circles: true, ..AssembleOptions::default() }).unwrap();
        assert_eq!(made.contigs[0].circular_overlap, None);
        assert!(!made.contigs[0].doc.is_circular());
        assert_eq!(made.contigs[0].doc.len(), 1400);
    }

    #[test]
    fn three_reads_tile_a_longer_molecule() {
        let dna = template(1400);
        let reads = [read("a", &dna[0..600], 40, false), read("b", &dna[450..1000], 40, true), read("c", &dna[850..1400], 40, false)];
        let made = assemble(&reads, &AssembleOptions::default()).unwrap();
        assert_eq!(made.contigs.len(), 1);
        assert_eq!(made.contigs[0].doc.seq, dna, "the three reads tile the whole molecule");
        assert_eq!(made.contigs[0].reads.len(), 3);
        assert_eq!(made.unplaced, Vec::<String>::new());
    }
}
