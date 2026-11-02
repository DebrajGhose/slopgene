//! Site-directed mutagenesis: a change to the bases of a plasmid, with the primers that make it
//! by whole-plasmid PCR.
//!
//! The method is the one NEB's Q5 kit and SnapGene's mutagenesis tool use. Two primers anneal
//! back to back on the circular template, so the whole plasmid is copied as one linear product
//! that carries the change at its ends, and a kinase, a ligase and DpnI then close the product
//! into the mutant plasmid and destroy the parental template. A substitution sits inside the
//! forward primer with matching bases on both sides of it. An insertion rides on the forward
//! primer's 5' end, or is split between the two primers' 5' ends when it is long. A deletion
//! lies between the primers, which anneal on either side of it.
//!
//! The primers are judged and ranked as [`crate::primer_design`] judges PCR primers, by the
//! bases that pair with the template. The melting temperature of a mutagenic primer is that of
//! its matching bases alone, as NEB's design tool computes it, and every primer must keep at
//! least [`MutagenesisOptions::min_flank`] matching bases on the 3' side of the change.

use crate::align;
use crate::alphabet::{self, revcomp};
use crate::edit;
use crate::error::{Error, Result};
use crate::model::{Document, Feature, Primer, QualValue, Strand};
use crate::primer_design::{Candidate, DesignOptions, check_other_sites, judge};
use crate::primers::{self, BindingRules, refresh_binding_sites};
use crate::span::Span;

/// What a change does to the bases.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ChangeKind {
    /// Bases swapped for as many others.
    Substitution,
    /// Bases added between two template bases.
    Insertion,
    /// Bases removed.
    Deletion,
    /// Bases swapped for a different number of others.
    Replacement,
}

impl ChangeKind {
    pub fn name(self) -> &'static str {
        match self {
            ChangeKind::Substitution => "substitution",
            ChangeKind::Insertion => "insertion",
            ChangeKind::Deletion => "deletion",
            ChangeKind::Replacement => "replacement",
        }
    }
}

/// A change to a template: the bases of `span` become `to`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Change {
    /// The template bases changed. Empty for an insertion, at the point where it goes in.
    pub span: Span,
    /// The template's bases there.
    pub from: Vec<u8>,
    /// The bases that take their place.
    pub to: Vec<u8>,
}

impl Change {
    pub fn kind(&self) -> ChangeKind {
        match (self.from.len(), self.to.len()) {
            (0, _) => ChangeKind::Insertion,
            (_, 0) => ChangeKind::Deletion,
            (a, b) if a == b => ChangeKind::Substitution,
            _ => ChangeKind::Replacement,
        }
    }

    /// The change in the notation of sequence variants, with 1-based template positions:
    /// `1200A>G`, `1200_1202ACG>GCC`, `1200_1201insGGG`, `1200_1210del` or
    /// `1200_1202delinsGCCTT`. Long runs of bases are counted rather than written out.
    pub fn label(&self, seq_len: usize) -> String {
        let text = |bases: &[u8]| if bases.len() <= 6 { String::from_utf8_lossy(bases).into_owned() } else { format!("{}bp", bases.len()) };
        let (start, end) = self.span.to_1based(seq_len.max(1));
        match self.kind() {
            ChangeKind::Substitution if self.from.len() == 1 => format!("{start}{}>{}", text(&self.from), text(&self.to)),
            ChangeKind::Substitution if self.from.len() <= 6 => format!("{start}_{end}{}>{}", text(&self.from), text(&self.to)),
            ChangeKind::Substitution | ChangeKind::Replacement => format!("{start}_{end}delins{}", text(&self.to)),
            ChangeKind::Insertion => {
                // The two template bases the insertion goes between.
                let before = if start == 1 { seq_len } else { start - 1 };
                format!("{before}_{start}ins{}", text(&self.to))
            }
            ChangeKind::Deletion if self.from.len() == 1 => format!("{start}del"),
            ChangeKind::Deletion => format!("{start}_{end}del"),
        }
    }
}

/// How the primers are designed.
#[derive(Clone, Debug, PartialEq)]
pub struct MutagenesisOptions {
    /// How the primers are judged: the melting temperature to aim for, the lengths allowed and
    /// the limits and weights. The tails in it are not used.
    pub design: DesignOptions,
    /// The fewest matching bases a primer must have on the 3' side of the change.
    pub min_flank: usize,
    /// The most matching bases the forward primer may carry before a substitution, so the
    /// change can sit near its middle.
    pub max_left_flank: usize,
    /// An insertion longer than this is split between the two primers' 5' ends.
    pub split_insertion_over: usize,
}

impl Default for MutagenesisOptions {
    fn default() -> Self {
        // NEB asks for the change at least ten bases from the 3' end, and splits insertions
        // beyond about twenty bases so neither primer grows too long.
        MutagenesisOptions { design: DesignOptions::default(), min_flank: 10, max_left_flank: 12, split_insertion_over: 20 }
    }
}

/// A forward and a reverse primer that anneal back to back and make the change together.
#[derive(Clone, Debug, PartialEq)]
pub struct MutagenicPair {
    /// Both primers, with their sites on the product. The forward primer's `tail_len` counts the
    /// new bases at its 5' end; a substitution inside it counts as annealing, so its `site` is
    /// the whole primer.
    pub forward: Candidate,
    pub reverse: Candidate,
    /// Where the two primers' 5' ends meet, 0-based on the product.
    pub junction: usize,
    /// Primer3's alignment scores between the two primers: anywhere, and ending at either 3' end.
    pub compl_any: f64,
    pub compl_end: f64,
    /// The rules the pair breaks between its primers. Each primer's own are in it.
    pub warnings: Vec<String>,
    /// Both primers' penalties plus the pair's, lower is better.
    pub penalty: f64,
}

impl MutagenicPair {
    /// The two primers as they are stored in a document, named after `name` and the change.
    pub fn primers(&self, name: &str, label: &str) -> (Primer, Primer) {
        let describe = |c: &Candidate| {
            let mut text = format!("mutagenic primer for {label}: anneals {} nt, Tm {:.1} °C", c.annealing().len(), c.tm);
            if c.tail_len > 0 {
                text.push_str(&format!(", {}-nt 5' tail", c.tail_len));
            }
            text
        };
        let mut forward = Primer::new(format!("{name}_{label}_F"), self.forward.text());
        forward.description = describe(&self.forward);
        let mut reverse = Primer::new(format!("{name}_{label}_R"), self.reverse.text());
        reverse.description = describe(&self.reverse);
        (forward, reverse)
    }

    /// How many rules the pair and its primers break together.
    fn faults(&self) -> usize {
        self.forward.warnings.len() + self.reverse.warnings.len() + self.warnings.len()
    }
}

/// A change made, with the primers that make it.
#[derive(Clone, Debug)]
pub struct Mutagenesis {
    pub change: Change,
    /// The change in the notation of sequence variants, such as `1200A>G`.
    pub label: String,
    /// The mutant plasmid, with the best pair's primers in it and the new bases marked.
    pub product: Document,
    /// Primer pairs that make it, best first. The first pair's primers are in the product.
    pub pairs: Vec<MutagenicPair>,
    /// The features the change touches.
    pub features: Vec<String>,
    /// Its effect on each coding feature, such as `AmpR: L191V`.
    pub effects: Vec<String>,
}

impl Mutagenesis {
    /// The change and its effects in one line.
    pub fn summary(&self) -> String {
        if self.effects.is_empty() {
            format!("{} ({})", self.label, self.change.kind().name())
        } else {
            format!("{} ({}; {})", self.label, self.change.kind().name(), self.effects.join("; "))
        }
    }
}

/// Make `to` the bases of `span` on the circular `template`, and design the primer pairs that
/// make the change by whole-plasmid PCR. The product carries the best pair's primers.
pub fn mutate(template: &Document, span: Span, to: &[u8], options: &MutagenesisOptions) -> Result<Mutagenesis> {
    if !template.molecule.is_nucleic() {
        return Err(Error::Invalid("mutagenesis needs a DNA template".into()));
    }
    if !template.is_circular() {
        return Err(Error::Invalid(
            "mutagenesis by whole-plasmid PCR needs a circular template; make the change on a linear molecule with an edit instead".into(),
        ));
    }
    let len = template.len();
    let span = span.normalize(len);
    if span.len() >= len {
        return Err(Error::Invalid("the change cannot cover the whole plasmid".into()));
    }
    let to = alphabet::upper(to);
    if to.iter().any(|&b| !alphabet::is_unambiguous(b)) {
        return Err(Error::Invalid("the new bases must be plain A, C, G and T".into()));
    }
    let from = alphabet::upper(&span.extract(&template.seq));
    if from == to {
        return Err(Error::Invalid("the new bases are the same as the template's, so there is nothing to change".into()));
    }
    let change = Change { span, from, to };
    let label = change.label(len);
    let (features, effects) = align::describe_change(template, span.start, &change.from, &change.to);

    // The mutant plasmid. A change through the origin that alters the length lands at base 1,
    // as the edit puts it there; otherwise the new bases start where the old ones did.
    let mut product = template.clone();
    edit::replace(&mut product, span, &change.to)?;
    let plen = product.len();
    let c_start = if span.end > len && change.from.len() != change.to.len() { 0 } else { span.start };
    let c = Span::new(c_start, c_start + change.to.len());
    product.name = format!("{} {label}", template.name).trim().to_string();
    product.meta.description = match effects.is_empty() {
        true => format!("{} with {label} by site-directed mutagenesis", template.name),
        false => format!("{} with {label} by site-directed mutagenesis ({})", template.name, effects.join("; ")),
    };
    if !change.to.is_empty() {
        let mut mark = Feature::new(label.clone(), "variation", c.normalize(plen), Strand::None);
        mark.set_qualifier("note", QualValue::Text(format!("{} of {} by site-directed mutagenesis", change.kind().name(), template.name)));
        product.features.push(mark);
    }

    let pairs = design_pairs(&product, c, &change, options)?;
    let (forward, reverse) = pairs[0].primers(&template.name, &label);
    product.primers.push(forward);
    product.primers.push(reverse);
    refresh_binding_sites(&mut product, &BindingRules::default());
    Ok(Mutagenesis { change, label, product, pairs, features, effects })
}

/// A base of the product, round the circle.
fn at(product: &Document, pos: i64) -> u8 {
    let len = product.len() as i64;
    product.seq[pos.rem_euclid(len) as usize].to_ascii_uppercase()
}

/// The product's bases from `start` to `end` (exclusive), round the circle.
fn bases(product: &Document, start: i64, end: i64) -> Vec<u8> {
    (start..end).map(|p| at(product, p)).collect()
}

/// The span of `count` bases of the product starting at `start`, round the circle.
fn span_at(product: &Document, start: i64, count: usize) -> Span {
    let len = product.len() as i64;
    let first = start.rem_euclid(len) as usize;
    Span::new(first, first + count).normalize(product.len())
}

/// Every junction worth trying, as an offset from the first new base: at or before it for a
/// substitution (so the change can sit near the forward primer's middle), at it for a deletion
/// or a short insertion, and inside a long insertion so each primer carries half.
fn junctions(change: &Change, options: &MutagenesisOptions) -> Vec<i64> {
    match change.kind() {
        ChangeKind::Insertion | ChangeKind::Replacement if change.to.len() > options.split_insertion_over => vec![(change.to.len() / 2) as i64],
        ChangeKind::Insertion | ChangeKind::Deletion => vec![0],
        ChangeKind::Substitution | ChangeKind::Replacement => (0..=options.max_left_flank as i64).map(|left| -left).collect(),
    }
}

/// Where a primer sits on the product, as [`candidate`] needs it: the span of the whole primer,
/// its strand, and how many bases at its 5' end are new.
struct Placement {
    site: Span,
    strand: Strand,
    tail_len: usize,
}

/// Judge one primer and wrap it as a candidate. `full` is the whole primer 5'->3', `annealing`
/// the bases of it that pair with the template, and `place` where the whole primer sits on the
/// product.
fn candidate(product: &Document, full: Vec<u8>, annealing: &[u8], place: Placement, extra_penalty: f64, options: &MutagenesisOptions) -> Candidate {
    let Placement { site, strand, tail_len } = place;
    let judged = judge(&full, annealing, &options.design);
    let mut candidate = Candidate {
        seq: full,
        tail_len,
        site,
        strand,
        tm: judged.tm,
        gc_percent: judged.gc_percent,
        self_any: judged.self_any,
        self_end: judged.self_end,
        end_stability: judged.end_stability,
        other_sites: 0,
        warnings: judged.warnings,
        penalty: judged.penalty + extra_penalty,
    };
    check_other_sites(product, &mut candidate, &options.design.limits);
    candidate
}

/// Design the primer pairs for a change that occupies `c` on the product, best first.
fn design_pairs(product: &Document, c: Span, change: &Change, options: &MutagenesisOptions) -> Result<Vec<MutagenicPair>> {
    let design = &options.design;
    if design.min_len < 10 || design.min_len > design.max_len || options.min_flank == 0 {
        return Err(Error::Invalid("primer lengths make no sense; use at least 10 bases and a flank of at least 1".into()));
    }
    let plen = product.len() as i64;
    let c_start = c.start as i64;
    let c_end = c_start + change.to.len() as i64;
    let longest = design.max_len.max(options.min_flank);
    if (longest as i64 + change.to.len() as i64 + design.max_len as i64) > plen {
        return Err(Error::Invalid("the plasmid is too small for primers on both sides of the change".into()));
    }

    let mut pairs = Vec::new();
    for j in junctions(change, options) {
        let junction = c_start + j;
        // Forward primers: from the junction over the change to `right` matching bases beyond.
        let mut forwards = Vec::new();
        for right in options.min_flank..=design.max_len {
            let end = c_end + right as i64;
            let full = bases(product, junction, end);
            // The matching bases: those before the change (when the primer starts before it)
            // and those after it. A deletion leaves no new bases, so they are one stretch.
            let mut annealing = if j < 0 { bases(product, junction, c_start) } else { Vec::new() };
            annealing.extend(bases(product, c_end, end));
            if annealing.len() < design.min_len || full.iter().any(|&b| !alphabet::is_unambiguous(b)) {
                continue;
            }
            let tail_len = if j > 0 {
                (c_end - junction) as usize
            } else if j == 0 {
                change.to.len()
            } else {
                0
            };
            // A substitution reads best near the middle of its primer, so an uneven split of
            // the matching bases costs a little.
            let extra = if j < 0 { 0.1 * ((-j) - right as i64).abs() as f64 } else { 0.0 };
            let place = Placement { site: span_at(product, junction, (end - junction) as usize), strand: Strand::Forward, tail_len };
            forwards.push(candidate(product, full, &annealing, place, extra, options));
        }
        // Reverse primers: `ra` matching bases before the change (or before the junction when
        // the junction lies before the change), plus the new bases between the change's start
        // and the junction when the junction lies inside an insertion.
        let mut reverses = Vec::new();
        let template_end = junction.min(c_start);
        for ra in design.min_len..=design.max_len {
            let start = template_end - ra as i64;
            let full = revcomp(&bases(product, start, junction));
            let annealing = revcomp(&bases(product, start, template_end));
            if full.iter().any(|&b| !alphabet::is_unambiguous(b)) {
                continue;
            }
            let tail_len = (junction - template_end).max(0) as usize;
            let place = Placement { site: span_at(product, start, (junction - start) as usize), strand: Strand::Reverse, tail_len };
            reverses.push(candidate(product, full, &annealing, place, 0.0, options));
        }
        let sort = |side: &mut Vec<Candidate>| {
            side.sort_by(|a, b| (a.warnings.len(), a.penalty).partial_cmp(&(b.warnings.len(), b.penalty)).unwrap_or(std::cmp::Ordering::Equal));
            side.truncate(12);
        };
        sort(&mut forwards);
        sort(&mut reverses);
        for forward in &forwards {
            for reverse in &reverses {
                let compl_any = primers::pair_any(&forward.seq, &reverse.seq);
                let compl_end = primers::pair_end(&forward.seq, &reverse.seq);
                let tm_gap = (forward.tm - reverse.tm).abs();
                let limits = &design.limits;
                let weights = &design.weights;
                let mut warnings = Vec::new();
                if compl_any > limits.max_pair_any {
                    warnings.push(format!("the primers pair with each other (score {compl_any:.1}, limit {:.0})", limits.max_pair_any));
                }
                if compl_end > limits.max_pair_end {
                    warnings.push(format!("the primers' 3' ends pair with each other (score {compl_end:.1}, limit {:.0})", limits.max_pair_end));
                }
                if tm_gap > limits.max_tm_difference {
                    warnings.push(format!("melting temperatures {tm_gap:.1} °C apart, more than {:.0}", limits.max_tm_difference));
                }
                let penalty =
                    forward.penalty + reverse.penalty + weights.pair_tm_difference * tm_gap + weights.pair_any * compl_any + weights.pair_end * compl_end;
                pairs.push(MutagenicPair {
                    forward: forward.clone(),
                    reverse: reverse.clone(),
                    junction: junction.rem_euclid(plen) as usize,
                    compl_any,
                    compl_end,
                    warnings,
                    penalty,
                });
            }
        }
    }
    pairs.sort_by(|a, b| (a.faults(), a.penalty).partial_cmp(&(b.faults(), b.penalty)).unwrap_or(std::cmp::Ordering::Equal));

    // Pairs that differ, so the list offers alternatives rather than one primer with many
    // partners.
    let mut chosen: Vec<MutagenicPair> = Vec::new();
    for pair in pairs {
        if chosen.len() >= design.count.max(1) {
            break;
        }
        if chosen.iter().any(|p| p.forward.seq == pair.forward.seq || p.reverse.seq == pair.reverse.seq) {
            continue;
        }
        chosen.push(pair);
    }
    if chosen.is_empty() {
        return Err(Error::Invalid("no primers fit around the change: the bases there are ambiguous".into()));
    }
    Ok(chosen)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alphabet::same_circle;
    use crate::model::Topology;
    use crate::pcr::pcr;
    use crate::translate::translate_feature;

    fn random_dna(n: usize, seed: u64) -> Vec<u8> {
        // A small linear congruential generator keeps the tests deterministic.
        let mut x = seed;
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    /// A 3 kb plasmid with a coding sequence at 1000..1300 whose protein is known.
    fn plasmid() -> Document {
        let mut seq = random_dna(3000, 7);
        let cds = b"ATGAAACTGGTTAGCGAAGATCCGAAACGTTGGCAGCATCTGACCGGTTTTGAAATCAACCGTCTGGCTAGCGGCGATCCGAAACGTCTGACCGAAGATTGGCAGAAAACCGGTGTTCATCGTATCAGCAAACTGGCGGATGAAGGTCGTTTTAGCCTGCCGGAAACCGGTGATCGTAAACTGGCGGAAGCGTTTCATCTGGGTAGCGATAAACGTGAACTGGCGGATCGTCTGAAAGCGACCGGTTTTGAACTGCATCCGAAACGTTGGTAA";
        assert_eq!(cds.len() % 3, 0);
        seq[1000..1000 + cds.len()].copy_from_slice(cds);
        let mut doc = Document::new_dna("pTest", seq, Topology::Circular);
        doc.features.push(Feature::new("geneX", "CDS", Span::new(1000, 1000 + cds.len()), Strand::Forward));
        doc
    }

    /// The pair's primers lie back to back on the product: the reverse primer ends where the
    /// forward one starts.
    fn assert_back_to_back(pair: &MutagenicPair, plen: usize) {
        assert_eq!(pair.forward.site.start, pair.junction, "forward primer starts at the junction");
        assert_eq!(pair.reverse.site.end % plen, pair.junction, "reverse primer ends at the junction");
        assert_eq!(pair.forward.strand, Strand::Forward);
        assert_eq!(pair.reverse.strand, Strand::Reverse);
    }

    /// A PCR on the product with the pair's primers copies the whole plasmid.
    fn assert_pcr_copies_product(m: &Mutagenesis) {
        let fwd = &m.product.primers[m.product.primers.len() - 2];
        let rev = &m.product.primers[m.product.primers.len() - 1];
        assert_eq!(fwd.sites.len(), 1, "{}: the forward primer anneals once on the product", fwd.name);
        assert_eq!(rev.sites.len(), 1, "{}: the reverse primer anneals once on the product", rev.name);
        let copy = pcr(&m.product, fwd, rev, &BindingRules::default()).unwrap();
        assert_eq!(copy.doc.len(), m.product.len());
        assert!(same_circle(&copy.doc.seq, &m.product.seq));
    }

    #[test]
    fn substitution_changes_one_codon_and_centres_the_primer() {
        let template = plasmid();
        // Codon 2 of geneX (AAA, K) becomes GCG (A): bases 1004..1006 (1-based) on the template.
        let m = mutate(&template, Span::new(1003, 1006), b"GCG", &MutagenesisOptions::default()).unwrap();
        assert_eq!(m.label, "1004_1006AAA>GCG");
        assert_eq!(m.change.kind(), ChangeKind::Substitution);
        assert_eq!(m.product.len(), template.len());
        assert_eq!(&m.product.seq[1003..1006], b"GCG");
        assert!(m.effects.iter().any(|e| e == "geneX: K2A"), "{:?}", m.effects);
        assert!(m.features.contains(&"geneX".to_string()));
        let gene = m.product.features.iter().find(|f| f.name == "geneX").unwrap();
        assert!(translate_feature(gene, &m.product).starts_with(b"MA"));
        assert!(m.product.features.iter().any(|f| f.kind == "variation" && f.name == m.label));
        let best = &m.pairs[0];
        assert_back_to_back(best, m.product.len());
        // The forward primer holds the new codon with matching bases on both sides of it.
        let fwd = String::from_utf8_lossy(&best.forward.seq).into_owned();
        assert!(fwd.contains("GCG"), "{fwd}");
        assert!(best.forward.site.start < 1003 && best.forward.site.end >= 1006 + 10, "{:?}", best.forward.site);
        assert_eq!(best.forward.tail_len, 0);
        assert!(best.forward.warnings.is_empty() && best.reverse.warnings.is_empty(), "{:?} {:?}", best.forward.warnings, best.reverse.warnings);
        assert!((best.forward.tm - 60.0).abs() <= 3.0 && (best.reverse.tm - 60.0).abs() <= 3.0);
        assert_pcr_copies_product(&m);
        assert!(m.product.name.ends_with(&m.label));
    }

    #[test]
    fn insertion_rides_on_the_forward_primer() {
        let template = plasmid();
        // Three bases after base 1003 (1-based): an in-frame insertion of one residue.
        let m = mutate(&template, Span::new(1003, 1003), b"GGC", &MutagenesisOptions::default()).unwrap();
        assert_eq!(m.label, "1003_1004insGGC");
        assert_eq!(m.product.len(), template.len() + 3);
        assert_eq!(&m.product.seq[1003..1006], b"GGC");
        assert!(m.effects.iter().any(|e| e.contains("in-frame insertion of 1 aa")), "{:?}", m.effects);
        let best = &m.pairs[0];
        assert_back_to_back(best, m.product.len());
        assert_eq!(best.forward.tail_len, 3);
        assert!(best.forward.seq.starts_with(b"GGC"));
        assert_eq!(best.junction, 1003);
        assert_pcr_copies_product(&m);
    }

    #[test]
    fn long_insertion_is_split_between_the_primers() {
        let template = plasmid();
        let insert = b"GGCGATTACAAGGATGACGACGATAAGGGC";
        let m = mutate(&template, Span::new(1003, 1003), insert, &MutagenesisOptions::default()).unwrap();
        assert_eq!(m.product.len(), template.len() + insert.len());
        let best = &m.pairs[0];
        assert_back_to_back(best, m.product.len());
        assert_eq!(best.junction, 1003 + insert.len() / 2);
        assert_eq!(best.forward.tail_len, insert.len() - insert.len() / 2);
        assert_eq!(best.reverse.tail_len, insert.len() / 2);
        assert!(best.forward.seq.starts_with(&insert[insert.len() / 2..]));
        assert!(best.reverse.seq.starts_with(&revcomp(&insert[..insert.len() / 2])));
        assert_pcr_copies_product(&m);
    }

    #[test]
    fn deletion_puts_the_primers_either_side_of_it() {
        let template = plasmid();
        // Bases 1004..1009 (1-based) go: two codons.
        let m = mutate(&template, Span::new(1003, 1009), b"", &MutagenesisOptions::default()).unwrap();
        assert_eq!(m.label, "1004_1009del");
        assert_eq!(m.change.kind(), ChangeKind::Deletion);
        assert_eq!(m.product.len(), template.len() - 6);
        assert!(m.effects.iter().any(|e| e.contains("in-frame deletion of 2 aa")), "{:?}", m.effects);
        let best = &m.pairs[0];
        assert_back_to_back(best, m.product.len());
        assert_eq!(best.junction, 1003);
        assert_eq!(best.forward.tail_len, 0);
        assert_eq!(best.reverse.tail_len, 0);
        assert!(!m.product.features.iter().any(|f| f.kind == "variation"), "a deletion leaves no bases to mark");
        assert_pcr_copies_product(&m);
    }

    #[test]
    fn replacement_and_frameshift_are_described() {
        let template = plasmid();
        // Two bases become five: a net gain of three keeps the frame.
        let m = mutate(&template, Span::new(1003, 1005), b"GCGTT", &MutagenesisOptions::default()).unwrap();
        assert_eq!(m.label, "1004_1005delinsGCGTT");
        assert_eq!(m.change.kind(), ChangeKind::Replacement);
        assert!(m.effects.iter().any(|e| e.contains("in-frame insertion of 1 aa")), "{:?}", m.effects);
        assert_pcr_copies_product(&m);
        // Two bases become four: a net gain of two shifts the frame.
        let m = mutate(&template, Span::new(1003, 1005), b"GCGT", &MutagenesisOptions::default()).unwrap();
        assert_eq!(m.label, "1004_1005delinsGCGT");
        assert!(m.effects.iter().any(|e| e.contains("frameshift")), "{:?}", m.effects);
        assert_pcr_copies_product(&m);
    }

    #[test]
    fn a_change_through_the_origin_works() {
        let template = plasmid();
        let len = template.len();
        let m = mutate(&template, Span::new(len - 2, len + 2), b"TTTT", &MutagenesisOptions::default()).unwrap();
        assert_eq!(m.product.len(), len);
        assert_eq!(&m.product.seq[len - 2..], b"TT");
        assert_eq!(&m.product.seq[..2], b"TT");
        assert_back_to_back(&m.pairs[0], len);
        assert_pcr_copies_product(&m);
    }

    #[test]
    fn refusals_say_why() {
        let template = plasmid();
        let options = MutagenesisOptions::default();
        assert!(mutate(&template, Span::new(10, 12), b"NN", &options).is_err());
        let same = template.seq[10..12].to_vec();
        assert!(mutate(&template, Span::new(10, 12), &same, &options).unwrap_err().to_string().contains("nothing to change"));
        let mut linear = template.clone();
        linear.topology = Topology::Linear;
        assert!(mutate(&linear, Span::new(10, 12), b"GG", &options).unwrap_err().to_string().contains("circular"));
    }
}
