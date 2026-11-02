//! The chromatogram view: a sequencing read's four dye traces, drawn from the shared core layout.
//!
//! The picture itself comes from `slopgene_core::render::chromatogram`, so it is the same here
//! as in an exported SVG or PNG. This module adds what only an app can do: it scrolls, it draws
//! only the rows on screen, a click picks a base and a drag picks a stretch, and the selection
//! it makes is the document's, so the sequence view and the map agree with it.

use crate::app::ViewSettings;
use crate::doc::DocTab;
use crate::scene_paint::{EguiMeasure, hit, paint};
use crate::style::Palette;
use eframe::egui::{self, Pos2, Rect, RichText, Sense, pos2, vec2};
use slopgene_core::Span;
use slopgene_core::render::chromatogram::{self, ChromatogramOptions};
use slopgene_core::render::{Rgba, Tag, Theme, thousands};

/// What the view shows, kept per document so each read remembers how it was being read.
#[derive(Clone, Debug)]
pub struct ChromSettings {
    /// Called bases in each row. Fewer bases means wider peaks.
    pub bases_per_row: usize,
    /// Draw each base's quality as a bar over it.
    pub quality: bool,
    /// Draw only the stretch that quality trimming keeps.
    pub trimmed_only: bool,
}

impl Default for ChromSettings {
    fn default() -> Self {
        ChromSettings { bases_per_row: 50, quality: true, trimmed_only: false }
    }
}

/// A scene colour from an interface colour, so the picture sits on the view's own background.
fn to_rgba(c: egui::Color32) -> Rgba {
    Rgba::new(c.r(), c.g(), c.b(), c.a())
}

/// The options the view draws with, for the width it has.
fn options_for(tab: &DocTab, settings: &ViewSettings, width: f32, palette: &Palette) -> ChromatogramOptions {
    let mut theme = if settings.dark { Theme::dark() } else { Theme::light() };
    theme.background = to_rgba(palette.canvas);
    // Only the stretch worth reading, when asked for: the same stretch the alignment uses.
    let kept = Some(tab.doc.usable()).filter(|s| !s.is_empty() && s.len() < tab.doc.len());
    let span = if tab.chromatogram.trimmed_only { kept } else { None };
    ChromatogramOptions {
        width,
        trace_height: 90.0,
        theme,
        font_size: 11.5,
        bases_per_row: tab.chromatogram.bases_per_row.clamp(10, 300),
        show_quality: tab.chromatogram.quality,
        show_trim: true,
        span,
        selection: tab.selection,
    }
}

/// Draw the view. The document keeps the selection, so clicking here moves the cursor and the
/// selection everywhere else too.
pub fn show(ui: &mut egui::Ui, tab: &mut DocTab, settings: &ViewSettings) {
    let palette = Palette::get(settings.dark);
    let Some(trace) = tab.doc.trace.clone() else {
        ui.add_space(20.0);
        ui.label(RichText::new(format!("{} has no trace, so there is no chromatogram to draw.", tab.doc.name)).color(palette.muted));
        ui.label(RichText::new("Open a sequencing read (.ab1 or .scf) to see one.").small().color(palette.faint));
        return;
    };
    toolbar(ui, tab, &trace, &palette);
    let len = tab.doc.len();
    let width = ui.available_width();
    let options = options_for(tab, settings, width, &palette);
    // The layout comes from the core, which draws the picture, so the rows the view scrolls
    // through are the rows it paints.
    let span = chromatogram::drawn_span(&tab.doc, &options);
    let per_row = chromatogram::bases_per_row(&tab.doc, &options);
    let row_h = chromatogram::row_height(&tab.doc, &options);
    let rows = chromatogram::rows(&tab.doc, &options);
    let total = chromatogram::height_for(&tab.doc, &options);

    // The row to bring into view, when the map or the panel asked for a base.
    let reveal = tab.scroll_to.take().filter(|&p| p < len).map(|p| p.saturating_sub(span.start) / per_row);
    // The base a press landed on, and the base a drag has reached.
    let mut started: Option<usize> = None;
    let mut dragged: Option<usize> = None;
    egui::ScrollArea::vertical().id_salt(("chromatogram", tab.id)).auto_shrink([false, false]).show_viewport(ui, |ui, viewport| {
        let (rect, response) = ui.allocate_exact_size(vec2(width, total.max(ui.available_height())), Sense::click_and_drag());
        ui.painter().rect_filled(rect, 0.0, palette.canvas);
        if let Some(row) = reveal {
            let at = Rect::from_min_size(pos2(rect.min.x, rect.min.y + chromatogram::PAD + row as f32 * row_h), vec2(10.0, row_h));
            ui.scroll_to_rect(at, Some(egui::Align::Center));
        }
        // Only the rows on screen are drawn: a long read is thousands of samples, and redrawing
        // all of them on every frame would cost more than it shows.
        let first_row = (((viewport.min.y - chromatogram::PAD) / row_h).floor().max(0.0) as usize).min(rows.saturating_sub(1));
        let last_row = (((viewport.max.y - chromatogram::PAD) / row_h).ceil() as usize).min(rows.saturating_sub(1));
        let shown = Span::new(chromatogram::row_span(&tab.doc, &options, first_row).start, chromatogram::row_span(&tab.doc, &options, last_row).end);
        if shown.is_empty() {
            return;
        }
        let scene = chromatogram::render(&tab.doc, &ChromatogramOptions { span: Some(shown), ..options.clone() });
        let origin = pos2(rect.min.x, rect.min.y + first_row as f32 * row_h);
        paint(&ui.painter_at(rect), &scene, origin);

        // What the pointer is over: a base anywhere in its own column.
        let base_at = |p: Pos2| match hit(&scene, [p.x - origin.x, p.y - origin.y], &EguiMeasure { ctx: ui.ctx() }) {
            Some(Tag::Base(ii)) => Some(ii),
            _ => None,
        };
        if let Some(p) = response.hover_pos()
            && let Some(ii) = base_at(p)
        {
            let quality = trace.quality.get(ii).map(|q| format!(", quality {q}")).unwrap_or_default();
            let base = tab.doc.seq.get(ii).copied().unwrap_or(b'N') as char;
            let trimmed = if trace.keeps(ii) { "" } else { ", trimmed off by quality" };
            response.clone().on_hover_text(format!("{base} at {}{quality}{trimmed}", thousands(ii + 1)));
        }
        // A click picks one base, a drag picks a stretch. The press that starts a drag arrives
        // with `dragged` already set, so the start is taken first and the drag only extends it.
        let at_pointer = response.interact_pointer_pos().and_then(base_at);
        if response.drag_started() {
            started = at_pointer;
        } else if response.dragged() {
            dragged = at_pointer;
        }
        if response.clicked() {
            started = at_pointer;
        }
    });
    // The document keeps the selection, so every other view follows it. A press puts the anchor
    // down, and dragging away from it takes in everything between.
    if let Some(ii) = started {
        tab.anchor = Some(ii);
        tab.select(Some(Span::new(ii, (ii + 1).min(len))));
    }
    if let Some(ii) = dragged {
        let anchor = tab.anchor.unwrap_or(ii).min(len.saturating_sub(1));
        let (from, to) = if ii >= anchor { (anchor, ii + 1) } else { (ii, anchor + 1) };
        tab.select(Some(Span::new(from, to.min(len))));
    }
}

/// The row of choices over the picture, and what the read is worth in one line.
fn toolbar(ui: &mut egui::Ui, tab: &mut DocTab, trace: &slopgene_core::Trace, palette: &Palette) {
    let len = tab.doc.len();
    let kept = trace.trimmed;
    ui.horizontal_wrapped(|ui| {
        ui.label(RichText::new("Bases per row").small().color(palette.muted));
        ui.add(egui::DragValue::new(&mut tab.chromatogram.bases_per_row).range(10..=300).speed(1.0));
        ui.add_space(8.0);
        ui.checkbox(&mut tab.chromatogram.quality, "Quality").on_hover_text("A bar over each base, taller the more the call can be trusted");
        if !kept.is_empty() && kept.len() < len {
            ui.checkbox(&mut tab.chromatogram.trimmed_only, "Only the kept bases").on_hover_text("Leave out the poor ends that quality trimming drops");
        }
        ui.add_space(8.0);
        if ui.small_button("Save picture…").on_hover_text("Write the whole chromatogram as an SVG or a PNG").clicked() {
            save(tab, palette);
        }
    });
    // What the read is worth, in the words a person would use about it.
    let mut words = format!("{} bases", thousands(len));
    if trace.has_quality(len) {
        words.push_str(&format!(" · mean quality {:.0}", trace.mean_quality()));
    }
    if !kept.is_empty() && kept.len() < len {
        let (start, end) = kept.to_1based(len.max(1));
        words.push_str(&format!(" · quality keeps {}..{}", thousands(start), thousands(end)));
    }
    if !trace.has_signal() {
        words.push_str(" · no signal in the file, so only the bases are drawn");
    }
    ui.label(RichText::new(words).small().color(palette.muted));
    ui.add_space(2.0);
}

/// Write the whole chromatogram to a file the user chooses.
fn save(tab: &mut DocTab, palette: &Palette) {
    let _ = palette;
    let name = format!("{}.svg", tab.doc.name.replace(['/', '\\', ':'], "_"));
    let Some(path) = rfd::FileDialog::new().add_filter("Picture", &["svg", "png"]).set_file_name(name).save_file() else { return };
    // The saved picture is the whole read at a comfortable width, not just what is on screen.
    let mut theme = Theme::light();
    theme.background = theme.background.with_alpha(255);
    let options = ChromatogramOptions {
        width: 1200.0,
        bases_per_row: tab.chromatogram.bases_per_row.clamp(10, 300),
        show_quality: tab.chromatogram.quality,
        theme,
        ..ChromatogramOptions::default()
    };
    let scene = chromatogram::render(&tab.doc, &options);
    match slopgene_script::files::save_scene(&scene, &path, 2.0) {
        Ok(()) => tab.notice = Some((format!("wrote {}", path.display()), std::time::Instant::now())),
        Err(e) => tab.notice = Some((e, std::time::Instant::now())),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use slopgene_core::model::{Document, Topology, Trace};

    /// A read with one clean peak per base.
    fn read(bases: &str) -> Document {
        let seq = bases.as_bytes().to_vec();
        let n = seq.len();
        let per_base = 12usize;
        let mut channels: [Vec<u16>; 4] = std::array::from_fn(|_| vec![40u16; n * per_base]);
        let mut peaks = Vec::new();
        for (ii, &base) in seq.iter().enumerate() {
            let at = ii * per_base + per_base / 2;
            peaks.push(at as u32);
            if let Some(channel) = Trace::channel_of(base) {
                channels[channel][at] = 900;
            }
        }
        let mut doc = Document::new_dna("read", seq, Topology::Linear);
        doc.trace = Some(Trace { quality: vec![40; n], peaks, channels, trimmed: Span::new(0, n) });
        doc
    }

    #[test]
    fn a_click_in_a_base_column_selects_that_base() {
        let doc = read(&"ACGT".repeat(20));
        let mut tab = DocTab::new(doc, None);
        let settings = ViewSettings::default();
        let palette = Palette::get(false);
        let options = options_for(&tab, &settings, 900.0, &palette);
        let scene = chromatogram::render(&tab.doc, &options);
        let measure = slopgene_core::render::ApproxMeasure;
        // Every point of a base's own column picks that base, wherever in the row it falls:
        // over its letter, down among the traces, or up among the quality bars. Only the band
        // carries the base, so a wide letter can never claim its neighbour's column.
        let band = |want: usize| {
            scene.items.iter().find_map(|item| match (&item.shape, &item.tag) {
                (slopgene_core::render::Shape::Polygon { points, .. }, Tag::Base(ii)) if *ii == want && points[3][1] - points[0][1] > 20.0 => {
                    Some(points.clone())
                }
                _ => None,
            })
        };
        let column = band(10).expect("base 10 is drawn");
        let (left, right, top, bottom) = (column[0][0], column[1][0], column[0][1], column[2][1]);
        for at in [0.1f32, 0.5, 0.9] {
            let x = left + (right - left) * at;
            for y in [top + 4.0, (top + bottom) / 2.0, bottom - 4.0] {
                assert_eq!(hit(&scene, [x, y], &measure), Some(Tag::Base(10)), "the column at {at} of its width, y {y}");
            }
        }
        // And its neighbours are their own columns, at every density the view allows.
        for per_row in [10usize, 50, 150, 300] {
            let dense = chromatogram::render(&tab.doc, &ChromatogramOptions { bases_per_row: per_row, ..options.clone() });
            for want in [0usize, 1, 7] {
                let column = dense
                    .items
                    .iter()
                    .find_map(|item| match (&item.shape, &item.tag) {
                        (slopgene_core::render::Shape::Polygon { points, .. }, Tag::Base(ii)) if *ii == want && points[3][1] - points[0][1] > 20.0 => {
                            Some(points.clone())
                        }
                        _ => None,
                    })
                    .expect("the base is drawn");
                let middle = [(column[0][0] + column[1][0]) / 2.0, (column[0][1] + column[2][1]) / 2.0];
                assert_eq!(hit(&dense, middle, &measure), Some(Tag::Base(want)), "{per_row} bases to a row, base {want}");
            }
        }
        tab.select(Some(Span::new(10, 11)));
        assert_eq!(tab.selection, Some(Span::new(10, 11)));
    }

    #[test]
    fn a_drag_takes_in_the_bases_between_its_two_ends() {
        // egui reports the press that starts a drag as dragging on the same frame, so the view
        // has to take the start first. Otherwise the anchor is never put down and the drag
        // selects only the base under the pointer.
        let doc = read(&"ACGT".repeat(20));
        let mut tab = DocTab::new(doc, None);
        let len = tab.doc.len();
        // What the view does on a press, then on each frame of the drag that follows.
        let press = |tab: &mut DocTab, ii: usize| {
            tab.anchor = Some(ii);
            tab.select(Some(Span::new(ii, (ii + 1).min(len))));
        };
        let drag_to = |tab: &mut DocTab, ii: usize| {
            let anchor = tab.anchor.unwrap_or(ii).min(len.saturating_sub(1));
            let (from, to) = if ii >= anchor { (anchor, ii + 1) } else { (ii, anchor + 1) };
            tab.select(Some(Span::new(from, to.min(len))));
        };
        press(&mut tab, 2);
        drag_to(&mut tab, 6);
        assert_eq!(tab.selection, Some(Span::new(2, 7)), "a drag forward takes in both ends");
        press(&mut tab, 30);
        drag_to(&mut tab, 25);
        assert_eq!(tab.selection, Some(Span::new(25, 31)), "and so does a drag backwards");
        press(&mut tab, len - 1);
        drag_to(&mut tab, len - 1);
        assert_eq!(tab.selection, Some(Span::new(len - 1, len)), "a drag that stays put selects one base");
    }

    #[test]
    fn the_view_draws_only_the_rows_on_screen() {
        // A long read: the rows on screen are a small part of it, and each row's bases are
        // numbered as they are in the whole read.
        let doc = read(&"ACGT".repeat(200));
        let tab = DocTab::new(doc, None);
        let settings = ViewSettings::default();
        let palette = Palette::get(false);
        let options = options_for(&tab, &settings, 900.0, &palette);
        let per_row = chromatogram::bases_per_row(&tab.doc, &options);
        let full = chromatogram::render(&tab.doc, &options);
        let shown = Span::new(chromatogram::row_span(&tab.doc, &options, 2).start, chromatogram::row_span(&tab.doc, &options, 3).end);
        let part = chromatogram::render(&tab.doc, &ChromatogramOptions { span: Some(shown), ..options.clone() });
        assert!(part.items.len() * 3 < full.items.len(), "two rows are far less work than forty");
        let bases: Vec<usize> = part
            .items
            .iter()
            .filter_map(|item| match (&item.shape, &item.tag) {
                (slopgene_core::render::Shape::Polygon { points, .. }, Tag::Base(ii)) if points[3][1] - points[0][1] > 20.0 => Some(*ii),
                _ => None,
            })
            .collect();
        assert_eq!(bases.first().copied(), Some(2 * per_row), "the rows keep their place in the read");
        assert_eq!(bases.last().copied(), Some(4 * per_row - 1));
    }

    #[test]
    fn only_the_kept_bases_can_be_drawn() {
        let mut doc = read(&"ACGT".repeat(50));
        let n = doc.len();
        if let Some(trace) = doc.trace.as_mut() {
            for q in trace.quality.iter_mut().take(20) {
                *q = 2;
            }
            trace.trimmed = trace.trim(n, Trace::TRIM_CUTOFF);
        }
        let mut tab = DocTab::new(doc, None);
        tab.chromatogram.trimmed_only = true;
        let settings = ViewSettings::default();
        let palette = Palette::get(false);
        let options = options_for(&tab, &settings, 900.0, &palette);
        let kept = tab.doc.trace.as_ref().unwrap().trimmed;
        assert!(kept.start >= 15, "the poor start is trimmed off: {kept:?}");
        assert_eq!(chromatogram::drawn_span(&tab.doc, &options), kept, "the view draws the kept stretch alone");
    }
}
