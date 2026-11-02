//! Sanger chromatograms: the four dye traces of a sequencing read.
//!
//! A read's file keeps the signal of the four dyes, the sample each called base sits at and the
//! quality of each call (see [`Trace`]). This module lays that out as a [`Scene`], row by row,
//! so the picture is the same in the app, in an SVG and in a PNG.
//!
//! The picture runs along the samples, not along the bases, which is how a sequencing machine's
//! own viewer draws it: a peak keeps its true width, so a run of bases that came out cramped or
//! smeared looks cramped or smeared here too. Each row still holds a fixed number of called
//! bases, so the rows line up down the page.

use super::scene::{Anchor, Scene, Shape, Tag};
use super::theme::{self, Theme};
use crate::model::{Document, Trace};
use crate::span::Span;

/// Room around the picture. A view that draws only the rows on screen needs it to place them.
pub const PAD: f32 = 12.0;
/// Height of the quality bars over a row.
const QUALITY_H: f32 = 20.0;
/// Height of the line of called bases.
const BASE_H: f32 = 15.0;
/// Height of the line of positions under a row.
const NUMBER_H: f32 = 15.0;
/// Space between one row and the next.
const ROW_GAP: f32 = 16.0;
/// The quality a full-height bar stands for. Phred 60 is the most a base caller reports.
const QUALITY_FULL: f32 = 60.0;
/// A position is written under every tenth base.
const NUMBER_EVERY: usize = 10;

/// How to draw a chromatogram.
#[derive(Clone, Debug)]
pub struct ChromatogramOptions {
    /// Width of the picture in pixels.
    pub width: f32,
    /// Height of one row's traces in pixels.
    pub trace_height: f32,
    pub theme: Theme,
    /// Size of the called bases in pixels. Positions are written a little smaller.
    pub font_size: f32,
    /// Called bases in each row.
    pub bases_per_row: usize,
    /// Draw each base's quality as a bar over it.
    pub show_quality: bool,
    /// Fade the bases that quality trimming leaves out (see [`Trace::trim`]).
    pub show_trim: bool,
    /// Draw only these bases (0-based, half-open). The whole read when `None`.
    pub span: Option<Span>,
    /// Bases to shade as selected.
    pub selection: Option<Span>,
}

impl Default for ChromatogramOptions {
    fn default() -> Self {
        ChromatogramOptions {
            width: 1000.0,
            trace_height: 90.0,
            theme: Theme::light(),
            font_size: 11.0,
            bases_per_row: 60,
            show_quality: true,
            show_trim: true,
            span: None,
            selection: None,
        }
    }
}

/// The sample boundary before called base `k`, where `k` may be the number of bases to mean the
/// boundary after the last one. Two bases are parted half way between their peaks, and the ends
/// reach out by half the gap beside them, so every base gets a slot of its own.
fn boundary(peaks: &[u32], k: usize) -> f64 {
    let n = peaks.len();
    if n == 0 {
        return 0.0;
    }
    // Before the first base, and after the last: half the gap next to it, or a few samples when
    // the read is a single base.
    if k == 0 {
        let gap = if n > 1 { f64::from(peaks[1]) - f64::from(peaks[0]) } else { 10.0 };
        return f64::from(peaks[0]) - gap / 2.0;
    }
    if k >= n {
        let gap = if n > 1 { f64::from(peaks[n - 1]) - f64::from(peaks[n - 2]) } else { 10.0 };
        return f64::from(peaks[n - 1]) + gap / 2.0;
    }
    (f64::from(peaks[k - 1]) + f64::from(peaks[k])) / 2.0
}

/// The signal of one channel at a sample that may fall between two, read between its neighbours.
/// A row starts and ends half way between two peaks, which is rarely a whole sample.
fn signal_at(channel: &[u16], s: f64) -> f64 {
    if channel.is_empty() {
        return 0.0;
    }
    let last = channel.len() - 1;
    if s <= 0.0 {
        return f64::from(channel[0]);
    }
    if s >= last as f64 {
        return f64::from(channel[last]);
    }
    let k = s.floor() as usize;
    let t = s - k as f64;
    f64::from(channel[k]) * (1.0 - t) + f64::from(channel[(k + 1).min(last)]) * t
}

/// The peaks to draw the read against: the file's own, or evenly spread when it gave none, so a
/// read with qualities but no trace (a FASTQ read) still draws its bases and their qualities.
///
/// Peaks that do not climb are no use either, since a row's edges are read from the peaks beside
/// it and a step backwards would put a base outside its own row.
fn peaks_for(trace: &Trace, bases: usize) -> Vec<u32> {
    if trace.peaks.len() == bases && trace.peaks.windows(2).all(|w| w[0] <= w[1]) {
        return trace.peaks.clone();
    }
    let samples = trace.channels.iter().map(Vec::len).max().unwrap_or(0);
    let step = if bases > 0 && samples > bases { samples as f64 / bases as f64 } else { 10.0 };
    (0..bases).map(|ii| (ii as f64 * step + step / 2.0) as u32).collect()
}

/// The height of the picture `render` would draw for these options, before drawing it.
pub fn height_for(doc: &Document, options: &ChromatogramOptions) -> f32 {
    PAD * 2.0 + rows(doc, options) as f32 * row_height(doc, options)
}

/// The bases to draw: those the options ask for, kept inside the read. A span that starts past
/// the end draws nothing rather than wrapping round to the start.
pub fn drawn_span(doc: &Document, options: &ChromatogramOptions) -> Span {
    let len = doc.len();
    match options.span {
        Some(span) => {
            let start = span.start.min(len);
            let end = span.end.clamp(start, len);
            Span::new(start, end)
        }
        None => Span::new(0, len),
    }
}

/// Called bases in each row: those asked for, never more than the picture holds, so the rows
/// stay countable however large a number is passed in.
pub fn bases_per_row(doc: &Document, options: &ChromatogramOptions) -> usize {
    options.bases_per_row.clamp(1, drawn_span(doc, options).len().max(1))
}

/// How many rows the picture has.
pub fn rows(doc: &Document, options: &ChromatogramOptions) -> usize {
    drawn_span(doc, options).len().div_ceil(bases_per_row(doc, options)).max(1)
}

/// The bases of row `row`, counted from 0. Empty past the last row.
pub fn row_span(doc: &Document, options: &ChromatogramOptions, row: usize) -> Span {
    let span = drawn_span(doc, options);
    let per_row = bases_per_row(doc, options);
    let first = span.start.saturating_add(row.saturating_mul(per_row)).min(span.end);
    Span::new(first, (first + per_row).min(span.end))
}

/// Whether the quality bars are drawn: asked for, and with a quality for every base to draw.
fn quality_shown(doc: &Document, options: &ChromatogramOptions) -> bool {
    options.show_quality && doc.trace.as_ref().is_some_and(|t| t.has_quality(doc.len()))
}

/// The height of one row: its quality bars, its bases, its traces, its positions and the gap
/// under it. A view scrolls by rows and draws only those on screen.
pub fn row_height(doc: &Document, options: &ChromatogramOptions) -> f32 {
    let quality = if quality_shown(doc, options) { QUALITY_H } else { 0.0 };
    quality + BASE_H + options.trace_height + NUMBER_H + ROW_GAP
}

/// Draw the read's chromatogram. A document with no trace draws its bases alone, which is all
/// there is to draw.
pub fn render(doc: &Document, options: &ChromatogramOptions) -> Scene {
    let theme = &options.theme;
    let empty = Trace::default();
    let trace = doc.trace.as_ref().unwrap_or(&empty);
    let rows = rows(doc, options);
    let row_h = row_height(doc, options);
    let inner_width = (options.width - PAD * 2.0).max(10.0);
    let mut scene = Scene::new(options.width, PAD * 2.0 + rows as f32 * row_h, theme.background);

    // The peaks of the whole read, so a row can reach into the bases beside it for its edges.
    let peaks = peaks_for(trace, doc.len());
    let has_signal = trace.has_signal();
    let has_quality = quality_shown(doc, options);
    // The tallest signal of the whole read, which keeps a quiet row from drawing its noise full
    // height: a row is scaled to its own tallest peak, but never to less than a quarter of this.
    let global_max = trace.channels.iter().flat_map(|c| c.iter()).copied().max().unwrap_or(0) as f64;

    for ii in 0..rows {
        let (first, last) = (row_span(doc, options, ii).start, row_span(doc, options, ii).end);
        if first >= last {
            break;
        }
        // Where this row sits, and the sample range it covers: from the boundary before its
        // first base to the boundary after its last, so the rows join without a gap or an overlap.
        let top = PAD + ii as f32 * row_h;
        let quality_top = top;
        let base_mid = top + if has_quality { QUALITY_H } else { 0.0 } + BASE_H / 2.0;
        let trace_top = top + if has_quality { QUALITY_H } else { 0.0 } + BASE_H;
        let baseline = trace_top + options.trace_height;
        let number_mid = baseline + NUMBER_H / 2.0;
        let (lo, hi) = (boundary(&peaks, first), boundary(&peaks, last));
        let width = (hi - lo).max(1.0);
        let x_of = |s: f64| PAD + ((s - lo) / width) as f32 * inner_width;

        // The row's own tallest signal, for the scale its traces are drawn at.
        let mut row_max = 0.0f64;
        if has_signal {
            let from = lo.floor().max(0.0) as usize;
            let to = (hi.ceil() as usize).min(trace.channels.iter().map(Vec::len).max().unwrap_or(0));
            for channel in &trace.channels {
                for &value in channel.iter().take(to).skip(from) {
                    row_max = row_max.max(f64::from(value));
                }
            }
        }
        let top_signal = row_max.max(global_max / 4.0).max(1.0);
        let y_of = |signal: f64| baseline - (signal / top_signal).min(1.0) as f32 * options.trace_height;

        // A band down each base's own column, from the quality bars to the baseline. It shades
        // the bases quality trimming leaves out, and it is the only shape tagged with the base,
        // so a click anywhere in the column lands on that base exactly. Tagging the letter too
        // would let a wide letter claim its neighbour's column at a crowded row.
        let shade_trimmed = options.show_trim && trace.has_quality(doc.len());
        let band_of = |base: usize| {
            let (x0, x1) = (x_of(boundary(&peaks, base)), x_of(boundary(&peaks, base + 1)));
            vec![[x0, quality_top], [x1, quality_top], [x1, baseline], [x0, baseline]]
        };
        for iii in first..last {
            let fill = if shade_trimmed && !trace.keeps(iii) { theme.faint.with_alpha(90) } else { theme.background.with_alpha(0) };
            scene.push(Shape::Polygon { points: band_of(iii), fill, stroke: None }, Tag::Base(iii));
        }
        // The selected bases, shaded over that.
        if let Some(selection) = options.selection.filter(|s| !s.is_empty()) {
            for iii in first..last {
                if selection.contains(iii, doc.len().max(1)) {
                    scene.push(Shape::Polygon { points: band_of(iii), fill: theme.selection, stroke: None }, Tag::Selection);
                }
            }
        }

        // The baseline under the traces, so an empty stretch still reads as a row.
        scene.push(Shape::Polyline { points: vec![[PAD, baseline], [PAD + inner_width, baseline]], color: theme.faint, width: 1.0 }, Tag::None);

        // The four dyes, each a line through its samples. The ends are read between two samples,
        // so a trace reaches exactly to the row's edges.
        if has_signal {
            for (iii, channel) in trace.channels.iter().enumerate() {
                if channel.is_empty() {
                    continue;
                }
                let last_sample = channel.len() as i64 - 1;
                let mut points = vec![[x_of(lo), y_of(signal_at(channel, lo))]];
                let from = (lo.ceil() as i64).max(0);
                let to = (hi.floor() as i64).min(last_sample);
                for iiii in from..=to {
                    points.push([x_of(iiii as f64), y_of(f64::from(channel[iiii as usize]))]);
                }
                points.push([x_of(hi), y_of(signal_at(channel, hi))]);
                scene.push(Shape::Polyline { points, color: theme::dye_color(iii, theme), width: 1.2 }, Tag::None);
            }
        }

        // Each called base over its own peak, in its dye's colour, with its quality as a bar
        // above it and its position under the row every tenth base.
        for iii in first..last {
            let base = doc.seq.get(iii).copied().unwrap_or(b'N').to_ascii_uppercase();
            let x = x_of(f64::from(peaks.get(iii).copied().unwrap_or(0)));
            // A base the trimming leaves out is written muted, the same test its band is shaded
            // by, so a read that keeps nothing reads as poor throughout instead of showing
            // full-colour letters over faded bands.
            let color = if shade_trimmed && !trace.keeps(iii) { theme.muted } else { theme::base_color(base, theme) };
            scene.push(
                Shape::Text { pos: [x, base_mid], text: (base as char).to_string(), size: options.font_size, color, anchor: Anchor::Middle, bold: false },
                Tag::None,
            );
            if has_quality {
                let quality = f32::from(trace.quality[iii]).min(QUALITY_FULL);
                let bar = (quality / QUALITY_FULL) * (QUALITY_H - 4.0);
                let (x0, x1) = (x_of(boundary(&peaks, iii)) + 0.5, x_of(boundary(&peaks, iii + 1)) - 0.5);
                if bar > 0.0 && x1 > x0 {
                    let bottom = quality_top + QUALITY_H - 2.0;
                    let rect = vec![[x0, bottom - bar], [x1, bottom - bar], [x1, bottom], [x0, bottom]];
                    scene.push(Shape::Polygon { points: rect, fill: quality_fill(quality, theme), stroke: None }, Tag::Base(iii));
                }
            }
            if (iii + 1) % NUMBER_EVERY == 0 {
                scene.push(
                    Shape::Text {
                        pos: [x, number_mid],
                        text: (iii + 1).to_string(),
                        size: options.font_size - 1.5,
                        color: theme.muted,
                        anchor: Anchor::Middle,
                        bold: false,
                    },
                    Tag::None,
                );
            }
        }
    }
    scene
}

/// The colour of a quality bar: green where the call is trustworthy, amber in the middle and red
/// where it is poor, at the thresholds base callers themselves use (Phred 30 and 20).
fn quality_fill(quality: f32, theme: &Theme) -> super::scene::Rgba {
    if quality >= 30.0 {
        theme.aligned.with_alpha(170)
    } else if quality >= 20.0 {
        theme.changed.with_alpha(170)
    } else {
        theme.missing.with_alpha(170)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Document, Topology};

    /// A read of these bases with a clean peak each: its own dye rises to 1000 at its peak and
    /// the others stay at 50.
    fn read(bases: &str, quality: u8) -> Document {
        let seq = bases.as_bytes().to_vec();
        let n = seq.len();
        let per_base = 12usize;
        let samples = n * per_base;
        let mut channels: [Vec<u16>; 4] = std::array::from_fn(|_| vec![50u16; samples]);
        let mut peaks = Vec::new();
        for (ii, &base) in seq.iter().enumerate() {
            let at = ii * per_base + per_base / 2;
            peaks.push(at as u32);
            if let Some(channel) = Trace::channel_of(base) {
                channels[channel][at] = 1000;
            }
        }
        let mut doc = Document::new_dna("read", seq, Topology::Linear);
        let mut trace = Trace { quality: vec![quality; n], peaks, channels, trimmed: Span::new(0, n) };
        trace.trimmed = trace.trim(n, Trace::TRIM_CUTOFF);
        doc.trace = Some(trace);
        doc
    }

    /// The bases a scene drew, by the band down each base's column, which is the one shape
    /// tagged with its base.
    fn bands(scene: &Scene) -> Vec<usize> {
        scene
            .items
            .iter()
            .filter_map(|item| match (&item.shape, &item.tag) {
                // The band runs the full height of the row; a quality bar is shorter.
                (Shape::Polygon { points, .. }, Tag::Base(ii)) if points[3][1] - points[0][1] > QUALITY_H => Some(*ii),
                _ => None,
            })
            .collect()
    }

    /// The called bases a scene wrote, in the order it wrote them, with the colour of each.
    fn letters(scene: &Scene, font_size: f32) -> Vec<(String, super::super::scene::Rgba)> {
        scene
            .items
            .iter()
            .filter_map(|item| match &item.shape {
                // The positions under a row are written smaller, so size tells the two apart.
                Shape::Text { text, size, color, .. } if *size >= font_size => Some((text.clone(), *color)),
                _ => None,
            })
            .collect()
    }

    #[test]
    fn every_base_is_drawn_once_over_its_own_peak() {
        let doc = read("ACGTACGTAC", 40);
        let options = ChromatogramOptions { bases_per_row: 10, ..ChromatogramOptions::default() };
        let scene = render(&doc, &options);
        assert_eq!(bands(&scene), (0..10).collect::<Vec<usize>>());
        assert_eq!(letters(&scene, options.font_size).iter().map(|(t, _)| t.as_str()).collect::<String>(), "ACGTACGTAC");
        // Four traces, one per dye, each reaching exactly to the row's two edges and no further.
        let lines: Vec<&Vec<[f32; 2]>> = scene
            .items
            .iter()
            .filter_map(|item| match &item.shape {
                Shape::Polyline { points, width, .. } if *width > 1.0 => Some(points),
                _ => None,
            })
            .collect();
        assert_eq!(lines.len(), 4);
        let right = options.width - PAD;
        for points in lines {
            assert!((points[0][0] - PAD).abs() < 0.01, "a trace starts at the left edge: {}", points[0][0]);
            assert!((points[points.len() - 1][0] - right).abs() < 0.01, "a trace ends at the right edge");
            assert!(points.iter().all(|p| p[0] >= PAD - 0.01 && p[0] <= right + 0.01), "a trace stays inside the row");
        }
    }

    #[test]
    fn the_rows_split_the_read_and_the_height_is_known_in_advance() {
        let doc = read(&"ACGT".repeat(25), 40);
        let options = ChromatogramOptions { bases_per_row: 30, ..ChromatogramOptions::default() };
        let scene = render(&doc, &options);
        assert_eq!(scene.height, height_for(&doc, &options), "the height is the same before and after drawing");
        assert_eq!(rows(&doc, &options), 4, "100 bases in rows of 30 make four rows");
        assert_eq!(bands(&scene), (0..100).collect::<Vec<usize>>(), "every base is drawn exactly once");
        // The rows the core hands a view are the rows it draws, and they join without a gap.
        for ii in 0..rows(&doc, &options) {
            let span = row_span(&doc, &options, ii);
            assert_eq!(span.start, ii * 30);
            assert_eq!(span.end, (ii * 30 + 30).min(100));
        }
        let baselines = scene.items.iter().filter(|item| matches!(&item.shape, Shape::Polyline { width, .. } if *width <= 1.0)).count();
        assert_eq!(baselines, 4, "one baseline per row");
    }

    #[test]
    fn a_part_of_the_read_can_be_drawn_on_its_own() {
        let doc = read(&"ACGT".repeat(10), 40);
        let options = ChromatogramOptions { span: Some(Span::new(8, 20)), bases_per_row: 30, ..ChromatogramOptions::default() };
        let scene = render(&doc, &options);
        assert_eq!(bands(&scene), (8..20).collect::<Vec<usize>>(), "only the bases asked for, numbered as they are in the read");
        // A span that runs off the end is cut to the read, and one that starts past it draws
        // nothing rather than wrapping round to the first base.
        let past = ChromatogramOptions { span: Some(Span::new(30, 100)), ..options.clone() };
        assert_eq!(drawn_span(&doc, &past), Span::new(30, 40));
        let beyond = ChromatogramOptions { span: Some(Span::new(60, 80)), ..options.clone() };
        assert_eq!(drawn_span(&doc, &beyond), Span::new(40, 40));
        assert!(bands(&render(&doc, &beyond)).is_empty());
    }

    #[test]
    fn a_read_without_a_trace_still_draws_its_bases() {
        // A FASTQ read has qualities and no signal, and a plain sequence has neither.
        let mut doc = read("ACGTACGT", 40);
        if let Some(trace) = doc.trace.as_mut() {
            trace.channels = std::array::from_fn(|_| Vec::new());
            trace.peaks = Vec::new();
        }
        let options = ChromatogramOptions::default();
        assert!(!doc.trace.as_ref().unwrap().has_signal());
        assert_eq!(bands(&render(&doc, &options)).len(), 8, "the bases are drawn from evenly spread peaks");
        let bare = Document::new_dna("plain", b"ACGT", Topology::Linear);
        assert_eq!(letters(&render(&bare, &options), options.font_size).len(), 4, "a document with no trace draws its bases");
        // Without qualities the quality strip is not reserved, so the rows are shorter.
        let shorter = row_height(&bare, &options);
        let taller = row_height(&doc, &options);
        assert!(taller > shorter, "a read with qualities has room for their bars: {taller} against {shorter}");
    }

    #[test]
    fn poor_bases_are_faded_and_their_quality_bars_are_short() {
        // A read whose second half is poor: trimming keeps the good start.
        let mut doc = read(&"ACGT".repeat(10), 40);
        let n = doc.len();
        if let Some(trace) = doc.trace.as_mut() {
            for q in trace.quality.iter_mut().skip(n / 2) {
                *q = 2;
            }
            trace.trimmed = trace.trim(n, Trace::TRIM_CUTOFF);
        }
        let kept = doc.trace.as_ref().unwrap().trimmed;
        assert!(kept.end <= n / 2 + 2 && kept.start == 0, "trimming keeps the good start: {kept:?}");
        let options = ChromatogramOptions { bases_per_row: 40, ..ChromatogramOptions::default() };
        let scene = render(&doc, &options);
        // A base outside the kept stretch is written muted, one inside it in its dye's colour.
        let theme = Theme::light();
        let written = letters(&scene, options.font_size);
        assert_eq!(written[0].1, theme::base_color(b'A', &theme));
        assert_eq!(written[n - 1].1, theme.muted, "a trimmed-off base is muted");
        // The poor half's quality bars are shorter than the good half's.
        let bar_height = |want: usize| {
            scene.items.iter().find_map(|item| match (&item.shape, &item.tag) {
                // The quality bar stays inside the quality strip, so it is shorter than the
                // band that runs the whole height of the row.
                (Shape::Polygon { points, .. }, Tag::Base(ii)) if *ii == want && points[3][1] - points[0][1] < QUALITY_H => Some(points[3][1] - points[0][1]),
                _ => None,
            })
        };
        let (good, poor) = (bar_height(0).unwrap(), bar_height(n - 1).unwrap());
        assert!(good > poor * 4.0, "a Phred 40 bar is far taller than a Phred 2 one: {good} and {poor}");
    }

    #[test]
    fn a_read_that_keeps_nothing_is_faded_throughout() {
        // Every base below the cutoff, so Mott's trimming keeps no stretch at all. The letters
        // and the bands behind them have to say the same thing about it.
        let doc = read(&"ACGT".repeat(10), 2);
        let trace = doc.trace.as_ref().unwrap();
        assert!(trace.trimmed.is_empty(), "nothing is worth keeping: {:?}", trace.trimmed);
        assert!(!trace.keeps(0) && !trace.keeps(doc.len() - 1));
        let options = ChromatogramOptions { bases_per_row: 40, ..ChromatogramOptions::default() };
        let scene = render(&doc, &options);
        let theme = Theme::light();
        assert!(letters(&scene, options.font_size).iter().all(|(_, color)| *color == theme.muted), "every letter is muted");
        let shaded = scene
            .items
            .iter()
            .filter(|item| {
                matches!((&item.shape, &item.tag), (Shape::Polygon { points, fill, .. }, Tag::Base(_)) if points[3][1] - points[0][1] > QUALITY_H && fill.a > 0)
            })
            .count();
        assert_eq!(shaded, doc.len(), "and every band behind them is shaded");
    }

    #[test]
    fn odd_reads_are_drawn_without_panicking() {
        let options = ChromatogramOptions::default();
        // No bases at all.
        let empty = Document::new_dna("empty", b"", Topology::Linear);
        assert!(bands(&render(&empty, &options)).is_empty());
        assert_eq!(rows(&empty, &options), 1);
        // One base.
        let one = read("A", 40);
        assert_eq!(bands(&render(&one, &options)), vec![0]);
        // More bases to a row than the read holds, and the largest number there is: the rows
        // stay countable rather than running off the end of the arithmetic.
        let doc = read(&"ACGT".repeat(5), 40);
        for per_row in [0, 1, 19, 20, 21, usize::MAX] {
            let wide = ChromatogramOptions { bases_per_row: per_row, span: Some(Span::new(4, 16)), ..options.clone() };
            let drawn = bands(&render(&doc, &wide));
            assert_eq!(drawn, (4..16).collect::<Vec<usize>>(), "bases_per_row {per_row}");
            assert!(rows(&doc, &wide) >= 1);
        }
        // Peaks that step backwards are no use for placing bases, so even spacing takes over
        // and nothing is drawn outside the picture.
        let mut jumbled = read("ACGTACGT", 40);
        if let Some(trace) = jumbled.trace.as_mut() {
            trace.peaks = vec![100, 50, 200, 10, 300, 20, 400, 30];
        }
        let scene = render(&jumbled, &options);
        assert_eq!(bands(&scene).len(), 8);
        for item in &scene.items {
            if let Shape::Text { pos, .. } = &item.shape {
                assert!(pos[0] >= 0.0 && pos[0] <= options.width, "a base is written inside the picture: {}", pos[0]);
            }
        }
        // Peaks past the end of the signal, and channels of different lengths.
        let mut ragged = read("ACGTACGT", 40);
        if let Some(trace) = ragged.trace.as_mut() {
            trace.peaks = vec![0, 10, 20, 30, 40, 50, 60, 5000];
            trace.channels[1].truncate(3);
            trace.channels[2].clear();
        }
        assert_eq!(bands(&render(&ragged, &options)).len(), 8);
    }
}
