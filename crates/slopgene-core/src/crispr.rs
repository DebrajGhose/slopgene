//! Guide RNAs for CRISPR nucleases.
//!
//! A guide is found by its PAM: a short motif the nuclease must see next to the DNA it cuts.
//! Every place that motif occurs, on either strand, gives one candidate protospacer beside it,
//! and the nuclease cuts a fixed distance from the PAM. That part is geometry, and this module
//! does it exactly: where the PAM is, what the protospacer reads, which strand it lies on, and
//! where the enzyme cuts in the molecule's own coordinates.
//!
//! What a guide is worth is a different question, and this module is careful about it. It
//! reports the things that can be measured and are agreed on: the GC of the guide, a run of
//! four or more Ts that would stop a U6 promoter transcribing it, and every other place in the
//! sequences you give it that the guide could also cut, counted by how many bases differ.
//!
//! It deliberately does **not** give an on-target efficiency score. The published scores
//! (Doench's Rule Set 2, and CFD for off-targets) are trained models with coefficient tables
//! that have to be reproduced exactly to mean anything. Guessing at them would produce numbers
//! that look authoritative and rank guides wrongly, which is worse than having no number, so
//! there is none. Rank by the off-target counts and the warnings, and take a trained score from
//! a tool that carries the real coefficients when you need one.
//!
//! The off-target search compares every position of every sequence given against every guide,
//! which suits plasmids and a handful of maps, the sequences a cloning lab has to hand. It is
//! not a genome-wide search and makes no claim to be one.

use crate::alphabet;
use crate::error::{Error, Result};
use crate::model::{Document, Strand};
use crate::search;
use crate::span::Span;

/// Where a nuclease cuts, as offsets along the protospacer from its 5' end. A blunt cutter has
/// the same offset for both strands.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Cut {
    /// The cut on the strand the protospacer lies on.
    pub own: usize,
    /// The cut on the other strand.
    pub other: usize,
}

impl Cut {
    pub fn is_blunt(self) -> bool {
        self.own == self.other
    }
}

/// A CRISPR nuclease: the motif it must see, where that motif sits, how long its guide is, and
/// where it cuts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Nuclease {
    pub name: &'static str,
    /// The PAM in IUPAC codes, read 5' to 3' on the strand the protospacer lies on.
    pub pam: &'static str,
    /// The PAM lies 3' of the protospacer (Cas9) rather than 5' of it (Cas12a).
    pub pam_after: bool,
    pub guide_len: usize,
    pub cut: Cut,
    /// What the entry is for, in a few words.
    pub note: &'static str,
}

/// The nucleases this knows. Each one's PAM, guide length and cut geometry are the published
/// ones; nothing here is inferred.
pub const NUCLEASES: &[Nuclease] = &[
    // SpCas9 sees NGG 3' of a 20-base protospacer and cuts bluntly three bases from it.
    Nuclease {
        name: "SpCas9",
        pam: "NGG",
        pam_after: true,
        guide_len: 20,
        cut: Cut { own: 17, other: 17 },
        note: "Streptococcus pyogenes Cas9, the usual one",
    },
    // The same enzyme also tolerates NAG, which matters when looking for off-targets.
    Nuclease {
        name: "SpCas9-NAG",
        pam: "NAG",
        pam_after: true,
        guide_len: 20,
        cut: Cut { own: 17, other: 17 },
        note: "SpCas9's tolerated PAM, for off-target searches",
    },
    // Engineered SpCas9 variants that need only NG, which gives many more places to cut.
    Nuclease { name: "SpCas9-NG", pam: "NG", pam_after: true, guide_len: 20, cut: Cut { own: 17, other: 17 }, note: "an engineered SpCas9 that reads NG" },
    // SaCas9 is small enough for one AAV; it reads NNGRRT and cuts bluntly three bases from it.
    Nuclease {
        name: "SaCas9",
        pam: "NNGRRT",
        pam_after: true,
        guide_len: 21,
        cut: Cut { own: 18, other: 18 },
        note: "Staphylococcus aureus Cas9, small enough for AAV",
    },
    // Cas12a reads a T-rich PAM 5' of its protospacer and leaves a staggered cut far from it,
    // after base 18 on the protospacer's strand and base 23 on the other, a 5' overhang of 5.
    Nuclease {
        name: "Cas12a",
        pam: "TTTV",
        pam_after: false,
        guide_len: 23,
        cut: Cut { own: 18, other: 23 },
        note: "Cas12a (Cpf1): a T-rich PAM and a staggered cut",
    },
];

/// The nuclease of that name, whatever its case.
pub fn nuclease(name: &str) -> Option<&'static Nuclease> {
    NUCLEASES.iter().find(|n| n.name.eq_ignore_ascii_case(name))
}

/// The GC a guide is expected to fall between. Outside this guides work less often, which is
/// the one range the literature broadly agrees on.
pub const GC_RANGE: (f64, f64) = (0.4, 0.8);

/// What to look for.
#[derive(Clone, Debug)]
pub struct GuideOptions {
    pub nuclease: &'static Nuclease,
    /// Only guides whose cut falls inside this stretch. The whole molecule when `None`.
    pub within: Option<Span>,
    /// How many bases may differ before a place stops counting as an off-target.
    pub max_mismatches: usize,
}

impl Default for GuideOptions {
    fn default() -> Self {
        GuideOptions { nuclease: &NUCLEASES[0], within: None, max_mismatches: 3 }
    }
}

/// Another place a guide could cut.
#[derive(Clone, Debug, PartialEq)]
pub struct OffTarget {
    /// The sequence it was found in.
    pub in_sequence: String,
    pub span: Span,
    pub strand: Strand,
    /// How many bases of the protospacer differ there.
    pub mismatches: usize,
}

/// One candidate guide.
#[derive(Clone, Debug, PartialEq)]
pub struct Guide {
    /// The protospacer, 5' to 3' on its own strand.
    pub seq: Vec<u8>,
    /// The PAM, 5' to 3' on the same strand.
    pub pam: Vec<u8>,
    /// Where the protospacer lies, in top-strand coordinates.
    pub span: Span,
    pub strand: Strand,
    /// Where the nuclease cuts, as top-strand boundaries counted the way a map labels an
    /// enzyme's cut: the number of bases before it. Both are the same for a blunt cutter.
    pub cut: (usize, usize),
    /// The fraction of the protospacer that is G or C.
    pub gc: f64,
    /// Features the cut falls inside.
    pub in_features: Vec<String>,
    /// What is wrong with it, in words.
    pub warnings: Vec<String>,
    /// Other places it could cut, nearest match first.
    pub off_targets: Vec<OffTarget>,
}

impl Guide {
    /// The protospacer and its PAM as text, which is what goes on an order form.
    pub fn text(&self) -> String {
        String::from_utf8_lossy(&self.seq).into_owned()
    }

    /// Off-targets that match perfectly, which are the ones that will certainly be cut.
    pub fn exact_off_targets(&self) -> usize {
        self.off_targets.iter().filter(|o| o.mismatches == 0).count()
    }

    /// The guide in one line.
    pub fn summary(&self) -> String {
        let where_ = if self.strand == Strand::Reverse { "reverse" } else { "forward" };
        let mut words = format!("{} {} ({}), GC {:.0}%, cuts after {}", self.text(), String::from_utf8_lossy(&self.pam), where_, self.gc * 100.0, self.cut.0);
        if !self.off_targets.is_empty() {
            words.push_str(&format!(", {} other site{}", self.off_targets.len(), if self.off_targets.len() == 1 { "" } else { "s" }));
        }
        words
    }
}

/// Whether a stretch of bases holds a run of four or more Ts, which ends a U6 transcript and so
/// stops the guide being made.
fn has_terminator(seq: &[u8]) -> bool {
    seq.windows(4).any(|w| w.iter().all(|b| b.eq_ignore_ascii_case(&b'T')))
}

/// The bases of a span, which may run past the end of a circular molecule.
fn bases_at(doc: &Document, span: Span) -> Option<Vec<u8>> {
    let len = doc.len();
    if len == 0 || span.is_empty() {
        return None;
    }
    if !doc.is_circular() && (span.start >= len || span.end > len) {
        return None;
    }
    let normalized = span.normalize(len);
    let bases = normalized.extract(&doc.seq);
    (bases.len() == span.len()).then(|| alphabet::upper(&bases))
}

/// Find every candidate guide of this nuclease.
///
/// Each PAM on either strand gives the protospacer beside it. A protospacer that runs off a
/// linear molecule, or that holds a base that is not A, C, G or T, is left out, since neither
/// can be ordered as an oligo.
pub fn guides(doc: &Document, options: &GuideOptions) -> Result<Vec<Guide>> {
    if !doc.molecule.is_nucleic() {
        return Err(Error::Invalid(format!("{} is not DNA, so it has no guides", doc.name)));
    }
    let nuclease = options.nuclease;
    let len = doc.len();
    if len == 0 {
        return Ok(Vec::new());
    }
    let mut found = Vec::new();
    // Every PAM, on both strands. The search takes IUPAC codes, so NGG and NNGRRT work as they
    // are written.
    for hit in search::find_dna(&doc.seq, doc.is_circular(), nuclease.pam.as_bytes(), 0, true) {
        // The protospacer lies beside the PAM, on the far side from the enzyme's own reading.
        // On the top strand a PAM that comes after the guide has the guide before it; a guide
        // on the bottom strand has everything mirrored.
        let guide_span = protospacer_span(hit.span, hit.strand, nuclease, len, doc.is_circular())?;
        if guide_span.start == usize::MAX {
            continue;
        }
        let Some(top_bases) = bases_at(doc, guide_span) else { continue };
        let Some(pam_bases) = bases_at(doc, hit.span) else { continue };
        if !top_bases.iter().all(|&b| alphabet::is_unambiguous(b)) {
            continue;
        }
        // Read on the strand the protospacer lies on.
        let (seq, pam) = match hit.strand {
            Strand::Reverse => (alphabet::revcomp(&top_bases), alphabet::revcomp(&pam_bases)),
            _ => (top_bases, pam_bases),
        };
        let cut = cut_positions(guide_span, hit.strand, nuclease, len);
        if let Some(within) = options.within
            && !within.contains(cut.0.min(len.saturating_sub(1)), len)
        {
            continue;
        }
        let gc = alphabet::gc_fraction(&seq);
        let mut warnings = Vec::new();
        if gc < GC_RANGE.0 || gc > GC_RANGE.1 {
            warnings.push(format!("GC is {:.0}%, outside the {:.0} to {:.0}% most guides work in", gc * 100.0, GC_RANGE.0 * 100.0, GC_RANGE.1 * 100.0));
        }
        if has_terminator(&seq) {
            warnings.push("it holds four Ts in a row, which ends a U6 transcript before the guide is finished".into());
        }
        let in_features = features_at(doc, cut.0);
        found.push(Guide { seq, pam, span: guide_span.normalize(len), strand: hit.strand, cut, gc, in_features, warnings, off_targets: Vec::new() });
    }
    found.sort_by_key(|g| (g.span.start, g.strand as u8));
    found.dedup_by(|a, b| a.span == b.span && a.strand == b.strand);
    Ok(found)
}

/// Where the protospacer sits, given where its PAM is.
fn protospacer_span(pam: Span, strand: Strand, nuclease: &Nuclease, len: usize, circular: bool) -> Result<Span> {
    let guide = nuclease.guide_len;
    // On the strand the guide lies on, the PAM is either after it or before it. Seen from the
    // top strand, a reverse-strand guide has those two the other way round.
    let after_on_top = matches!(strand, Strand::Reverse) != nuclease.pam_after;
    let span = if after_on_top {
        // The guide ends where the PAM begins. On a circle it may reach back past the origin,
        // which is written as a span whose end runs past the length.
        Some(before(pam.start, guide, len, circular)?)
    } else {
        Some(Span::new(pam.end, pam.end + guide))
    };
    let Some(span) = span else { return Ok(unusable()) };
    if !circular && span.end > len {
        return Ok(unusable());
    }
    Ok(span)
}

/// A span of `width` bases ending at `at`, reaching back past the origin of a circle when it
/// has to. On a linear molecule there is nothing before the first base, so it is unusable.
fn before(at: usize, width: usize, len: usize, circular: bool) -> Result<Span> {
    if at >= width {
        return Ok(Span::new(at - width, at));
    }
    if circular && len >= width {
        return Ok(Span::new(at + len - width, at + len));
    }
    Ok(unusable())
}

/// A span that marks "there is no room for this", which the caller passes over.
fn unusable() -> Span {
    Span::new(usize::MAX, usize::MAX)
}

/// The two cut boundaries in top-strand coordinates.
fn cut_positions(guide: Span, strand: Strand, nuclease: &Nuclease, len: usize) -> (usize, usize) {
    let wrap = |at: usize| if len == 0 { 0 } else { at % len };
    match strand {
        // The guide reads along the top strand, so its offsets count up from its start.
        Strand::Reverse => {
            // The guide reads along the bottom strand: its 5' end is the span's high end, so
            // the offsets count down from there.
            let from = guide.start + guide.len();
            (wrap(from.saturating_sub(nuclease.cut.own)), wrap(from.saturating_sub(nuclease.cut.other)))
        }
        _ => (wrap(guide.start + nuclease.cut.own), wrap(guide.start + nuclease.cut.other)),
    }
}

/// The features a cut falls inside, by name.
fn features_at(doc: &Document, at: usize) -> Vec<String> {
    let len = doc.len();
    let mut names: Vec<String> =
        doc.features.iter().filter(|f| !f.name.is_empty() && f.span(len).contains(at.min(len.saturating_sub(1)), len)).map(|f| f.name.clone()).collect();
    names.sort();
    names.dedup();
    names
}

/// Find every other place each guide could cut, in the sequences given.
///
/// A place counts when the protospacer matches to within `max_mismatches` and a PAM the
/// nuclease reads sits beside it. The guide's own site is not an off-target, so the place it
/// came from is left out.
pub fn off_targets(guides: &mut [Guide], searched: &[&Document], options: &GuideOptions) {
    let nuclease = options.nuclease;
    for guide in guides.iter_mut() {
        let mut found = Vec::new();
        for doc in searched {
            if !doc.molecule.is_nucleic() {
                continue;
            }
            let len = doc.len();
            for hit in search::find_dna(&doc.seq, doc.is_circular(), &guide.seq, options.max_mismatches, true) {
                // The PAM has to be there too, or the nuclease never cuts.
                let Ok(pam_span) = pam_span(hit.span, hit.strand, nuclease, len, doc.is_circular()) else { continue };
                if pam_span.start == usize::MAX {
                    continue;
                }
                let Some(top) = bases_at(doc, pam_span) else { continue };
                let pam = if hit.strand == Strand::Reverse { alphabet::revcomp(&top) } else { top };
                if pam.len() != nuclease.pam.len() || !pam.iter().zip(nuclease.pam.as_bytes()).all(|(&b, &p)| alphabet::iupac_matches(p, b)) {
                    continue;
                }
                // The guide's own site is where it came from, not somewhere else it would cut.
                let here = hit.span.normalize(len.max(1));
                if hit.mismatches == 0 && here == guide.span && hit.strand == guide.strand {
                    continue;
                }
                found.push(OffTarget { in_sequence: doc.name.clone(), span: here, strand: hit.strand, mismatches: hit.mismatches });
            }
        }
        found.sort_by_key(|o| (o.mismatches, o.in_sequence.clone(), o.span.start));
        if found.iter().any(|o| o.mismatches == 0) {
            guide.warnings.push("it matches somewhere else perfectly, so it will cut there too".into());
        }
        guide.off_targets = found;
    }
}

/// Where the PAM sits, given where the protospacer is. The reverse of [`protospacer_span`].
fn pam_span(guide: Span, strand: Strand, nuclease: &Nuclease, len: usize, circular: bool) -> Result<Span> {
    let pam_len = nuclease.pam.len();
    let after_on_top = matches!(strand, Strand::Reverse) != nuclease.pam_after;
    let span = if after_on_top { Span::new(guide.end, guide.end + pam_len) } else { before(guide.start, pam_len, len, circular)? };
    if span.start == usize::MAX || (!circular && span.end > len) {
        return Ok(unusable());
    }
    Ok(span)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Feature, Topology};

    fn dna(bases: &str) -> Document {
        Document::new_dna("test", bases.as_bytes(), Topology::Linear)
    }

    #[test]
    fn a_forward_guide_sits_before_its_pam_and_cuts_three_bases_in() {
        // Twenty bases, then AGG: one SpCas9 site on the top strand.
        let guide_bases = "ACGTACGTACGTACGTACGT";
        let doc = dna(&format!("TTTT{guide_bases}AGGTTTT"));
        let found = guides(&doc, &GuideOptions::default()).unwrap();
        let forward: Vec<&Guide> = found.iter().filter(|g| g.strand == Strand::Forward).collect();
        assert_eq!(forward.len(), 1, "{:?}", found.iter().map(|g| g.summary()).collect::<Vec<_>>());
        let guide = forward[0];
        assert_eq!(guide.text(), guide_bases);
        assert_eq!(guide.pam, b"AGG");
        assert_eq!(guide.span, Span::new(4, 24));
        // SpCas9 cuts bluntly three bases from the PAM, which is 17 along the protospacer.
        assert_eq!(guide.cut, (21, 21));
        assert!(guide.cut.0 + 3 == guide.span.end, "the cut is three bases before the PAM");
    }

    #[test]
    fn a_reverse_guide_is_read_on_its_own_strand() {
        // CCT on the top strand is AGG read on the bottom one, so the guide lies to its right.
        let doc = dna("TTTTCCTACGTACGTACGTACGTACGTTTTT");
        let found = guides(&doc, &GuideOptions::default()).unwrap();
        let reverse: Vec<&Guide> = found.iter().filter(|g| g.strand == Strand::Reverse).collect();
        assert_eq!(reverse.len(), 1, "{:?}", found.iter().map(|g| g.summary()).collect::<Vec<_>>());
        let guide = reverse[0];
        assert_eq!(guide.span, Span::new(7, 27));
        // Read on the bottom strand, the guide is the reverse complement of the top bases.
        let top = &doc.seq[7..27];
        assert_eq!(guide.seq, alphabet::revcomp(top));
        assert_eq!(guide.pam, b"AGG");
        // Its 5' end is the high coordinate, so the cut is three bases from the PAM again.
        assert_eq!(guide.cut, (10, 10));
        assert_eq!(guide.cut.0, guide.span.start + 3);
    }

    #[test]
    fn a_guide_that_runs_off_the_end_is_not_offered() {
        // The PAM is there but there is no room for twenty bases before it.
        let doc = dna("ACGTAGGTTTT");
        assert!(guides(&doc, &GuideOptions::default()).unwrap().is_empty());
    }

    #[test]
    fn ambiguous_bases_rule_a_guide_out() {
        let doc = dna(&format!("{}AGG", "ACGTACGTNCGTACGTACGT"));
        assert!(guides(&doc, &GuideOptions::default()).unwrap().iter().all(|g| g.strand != Strand::Forward));
    }

    #[test]
    fn a_poor_guide_says_why() {
        // All A and T: the GC is far too low, and the four Ts end a U6 transcript.
        let doc = dna(&format!("{}TGG", "ATTTTATATATATATATATA"));
        let found = guides(&doc, &GuideOptions::default()).unwrap();
        let guide = found.iter().find(|g| g.strand == Strand::Forward).expect("a forward guide");
        assert_eq!(guide.gc, 0.0);
        assert!(guide.warnings.iter().any(|w| w.contains("GC is 0%")), "{:?}", guide.warnings);
        assert!(guide.warnings.iter().any(|w| w.contains("four Ts in a row")), "{:?}", guide.warnings);
    }

    #[test]
    fn every_pam_of_the_set_is_found_and_the_enzymes_differ() {
        // One stretch with an NGG and a TTTV site in it.
        let doc = dna("TTTAGGTACCGGTTAACCGGTTAACCGGTTAACCGGTTAACCGGTTAACCGGTTAACCGG");
        let sp = guides(&doc, &GuideOptions::default()).unwrap();
        assert!(!sp.is_empty(), "SpCas9 finds NGG sites");
        assert!(sp.iter().all(|g| g.seq.len() == 20 && g.pam.len() == 3));
        let cas12a = GuideOptions { nuclease: nuclease("Cas12a").unwrap(), ..GuideOptions::default() };
        let found = guides(&doc, &cas12a).unwrap();
        assert!(found.iter().all(|g| g.seq.len() == 23 && g.pam.len() == 4), "Cas12a has a longer guide and a four-base PAM");
        // Cas12a's PAM comes before its protospacer, and its cut is staggered.
        if let Some(guide) = found.first() {
            assert_ne!(guide.cut.0, guide.cut.1, "Cas12a leaves a staggered cut");
            assert!(!nuclease("Cas12a").unwrap().cut.is_blunt());
        }
        assert!(nuclease("SpCas9").unwrap().cut.is_blunt());
        assert!(nuclease("nonesuch").is_none());
    }

    #[test]
    fn a_guide_that_matches_elsewhere_is_told_so() {
        // The same twenty bases with a PAM, twice over, and a third copy with one base changed.
        let guide_bases = "ACGTACGTACGTACGTACGT";
        let mut nearly = guide_bases.to_string();
        nearly.replace_range(3..4, "A");
        let doc = dna(&format!("TTTT{guide_bases}AGGTTTTTTTT{guide_bases}CGGTTTT{nearly}TGGTTTT"));
        let options = GuideOptions::default();
        let mut found = guides(&doc, &options).unwrap();
        off_targets(&mut found, &[&doc], &options);
        let guide = found.iter().find(|g| g.text() == guide_bases && g.strand == Strand::Forward).expect("the guide");
        // Its own site is not an off-target, but the second perfect copy and the near one are.
        let exact = guide.exact_off_targets();
        assert_eq!(exact, 1, "the other perfect copy: {:?}", guide.off_targets);
        assert!(guide.off_targets.iter().any(|o| o.mismatches == 1), "the near copy too: {:?}", guide.off_targets);
        assert!(guide.warnings.iter().any(|w| w.contains("matches somewhere else perfectly")), "{:?}", guide.warnings);
        // Off-targets come nearest match first.
        assert!(guide.off_targets.windows(2).all(|w| w[0].mismatches <= w[1].mismatches));
    }

    #[test]
    fn off_targets_are_only_counted_where_a_pam_sits_too() {
        // The guide occurs twice, but only one copy has a PAM next to it.
        let guide_bases = "ACGTACGTACGTACGTACGT";
        let doc = dna(&format!("TTTT{guide_bases}AGGTTTTTTTT{guide_bases}TTTTTTT"));
        let options = GuideOptions::default();
        let mut found = guides(&doc, &options).unwrap();
        off_targets(&mut found, &[&doc], &options);
        let guide = found.iter().find(|g| g.text() == guide_bases && g.strand == Strand::Forward).expect("the guide");
        assert_eq!(guide.exact_off_targets(), 0, "the copy with no PAM is not a place it can cut: {:?}", guide.off_targets);
    }

    #[test]
    fn a_cut_inside_a_feature_says_which() {
        let guide_bases = "ACGTACGTACGTACGTACGT";
        let mut doc = dna(&format!("TTTT{guide_bases}AGGTTTT"));
        doc.features.push(Feature::new("GFP", "CDS", Span::new(10, 26), Strand::Forward));
        let found = guides(&doc, &GuideOptions::default()).unwrap();
        let guide = found.iter().find(|g| g.strand == Strand::Forward).expect("a guide");
        assert_eq!(guide.in_features, vec!["GFP".to_string()]);
        // Asking only for guides that cut inside the feature keeps it; asking elsewhere does not.
        let inside = GuideOptions { within: Some(Span::new(10, 26)), ..GuideOptions::default() };
        assert!(guides(&doc, &inside).unwrap().iter().any(|g| g.strand == Strand::Forward));
        let elsewhere = GuideOptions { within: Some(Span::new(0, 5)), ..GuideOptions::default() };
        assert!(guides(&doc, &elsewhere).unwrap().iter().all(|g| g.strand != Strand::Forward));
    }

    #[test]
    fn a_guide_can_run_through_the_origin_of_a_circle() {
        // The PAM sits at the very start, so its guide wraps round the end of the circle.
        let guide_bases = "ACGTACGTACGTACGTACGT";
        let mut doc = dna(&format!("AGG{}{guide_bases}", "TTTTTTTTTT"));
        doc.topology = Topology::Circular;
        let found = guides(&doc, &GuideOptions::default()).unwrap();
        let wrapped = found.iter().find(|g| g.strand == Strand::Forward && g.text() == guide_bases);
        assert!(wrapped.is_some(), "a guide that runs through the origin is found: {:?}", found.iter().map(|g| g.summary()).collect::<Vec<_>>());
    }

    #[test]
    fn what_has_no_guides_says_so() {
        let protein = Document { molecule: crate::model::Molecule::Protein, ..dna("MKV") };
        assert!(guides(&protein, &GuideOptions::default()).is_err());
        assert!(guides(&dna(""), &GuideOptions::default()).unwrap().is_empty());
        assert!(guides(&dna("ACGTACGTACGT"), &GuideOptions::default()).unwrap().is_empty());
    }
}
