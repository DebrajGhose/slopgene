//! `slopgene render`: draw a map as SVG or PNG.

use crate::enzyme_cmd::choose_enzymes;
use crate::util::*;
use anyhow::{Result, anyhow};
use serde_json::json;
use slopgene_core::render::{self, ApproxMeasure, MapOptions, Scene, Theme};
use std::path::{Path, PathBuf};

/// Write a scene as SVG, or as PNG (rasterised at `scale`) when the path ends in `.png`.
pub fn save_scene(scene: &Scene, path: &Path, scale: f32) -> Result<()> {
    slopgene_script::files::save_scene(scene, path, scale).map_err(|e| anyhow!(e))
}

#[allow(clippy::too_many_arguments)]
pub fn run(
    path: &str,
    output: Option<&str>,
    width: f32,
    height: f32,
    enzymes: &str,
    dark: bool,
    scale: f32,
    font_size: f32,
    linear: bool,
    gc: bool,
    colors: &str,
) -> Result<Output> {
    let colors = render::ColorMode::parse(colors).ok_or_else(|| anyhow!("--colors must be palette or file"))?;
    let input = PathBuf::from(path);
    let mut doc = load(&input)?;
    if linear {
        doc.topology = slopgene_core::Topology::Linear;
    }
    let marks = if enzymes.eq_ignore_ascii_case("none") {
        Vec::new()
    } else {
        let db = enzyme_db();
        let chosen = choose_enzymes(db, enzymes)?;
        render::unique_cutter_marks(&doc, &chosen)
    };
    let options = MapOptions {
        width,
        height,
        theme: if dark { Theme::dark() } else { Theme::light() },
        font_size,
        enzymes: marks,
        colors,
        gc_plot: gc,
        ..MapOptions::default()
    };
    let scene = render::render_map(&doc, &options, &ApproxMeasure);
    let target = output.map(PathBuf::from).unwrap_or_else(|| input.with_extension("svg"));
    save_scene(&scene, &target, scale)?;
    let value = json!({ "output": path_text(&target), "width": scene.width, "height": scene.height, "enzymes_marked": options.enzymes.len() });
    Ok(Output::new(value, format!("wrote {}", path_text(&target))))
}

/// What `slopgene chromatogram` draws.
pub struct ChromatogramPlan<'a> {
    pub path: &'a str,
    pub output: Option<&'a str>,
    pub width: f32,
    pub trace_height: f32,
    pub bases_per_row: usize,
    /// Only these bases, 1-based and inclusive, such as "20..300".
    pub range: Option<&'a str>,
    /// Draw only the bases that quality trimming keeps.
    pub trimmed: bool,
    pub dark: bool,
    pub scale: f32,
    pub font_size: f32,
    pub quality: bool,
}

/// Draw a sequencing read's chromatogram: the four dye traces with the called bases over them.
pub fn chromatogram(plan: &ChromatogramPlan) -> Result<Output> {
    let input = PathBuf::from(plan.path);
    let doc = load(&input)?;
    if !doc.molecule.is_nucleic() {
        return Err(anyhow!("{} is not DNA, so it has no chromatogram", doc.name));
    }
    // The bases to draw: a range given by hand, the stretch quality trimming keeps, or all of them.
    let span = match (plan.range, plan.trimmed) {
        (Some(range), _) => Some(slopgene_core::span::parse_range(range, doc.len(), false).map_err(|e| anyhow!(e))?),
        (None, true) => Some(doc.usable()),
        (None, false) => None,
    };
    let options = slopgene_core::render::chromatogram::ChromatogramOptions {
        width: plan.width,
        trace_height: plan.trace_height,
        theme: if plan.dark { Theme::dark() } else { Theme::light() },
        font_size: plan.font_size,
        bases_per_row: plan.bases_per_row,
        show_quality: plan.quality,
        show_trim: true,
        span,
        selection: None,
    };
    let scene = slopgene_core::render::chromatogram::render(&doc, &options);
    let target = plan.output.map(PathBuf::from).unwrap_or_else(|| input.with_extension("svg"));
    save_scene(&scene, &target, plan.scale)?;
    // What the picture holds, so a script can check it without opening the file.
    let drawn = span.unwrap_or_else(|| slopgene_core::Span::new(0, doc.len()));
    let (start, end) = drawn.to_1based(doc.len().max(1));
    let trace = doc.trace.as_ref();
    let value = json!({
        "output": path_text(&target),
        "read": doc.name,
        "bases": doc.len(),
        "drawn": { "start": start, "end": end, "length": drawn.len() },
        "has_signal": trace.is_some_and(|t| t.channels.iter().any(|c| !c.is_empty())),
        "mean_quality": trace.map(|t| (t.mean_quality() * 10.0).round() / 10.0),
        "width": scene.width,
        "height": scene.height,
    });
    Ok(Output::new(value, format!("wrote {} ({} of {} bases)", path_text(&target), drawn.len(), doc.len())))
}
