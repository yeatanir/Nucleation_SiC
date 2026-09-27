#!/usr/bin/env python3
from __future__ import annotations

from pathlib import Path
import textwrap

import pandas as pd
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN
from pptx.util import Inches, Pt


ROOT = Path(__file__).resolve().parents[1]
OUTDIR = ROOT / "outputs" / "slide_deck"
PPTX = OUTDIR / "sic_pvt_model_status_2026-08-27.pptx"
OUTLINE = OUTDIR / "sic_pvt_model_status_2026-08-27.md"


COLORS = {
    "ink": RGBColor(24, 32, 38),
    "muted": RGBColor(90, 100, 108),
    "accent": RGBColor(24, 107, 99),
    "accent2": RGBColor(126, 74, 34),
    "line": RGBColor(210, 216, 220),
    "bg": RGBColor(247, 248, 246),
    "white": RGBColor(255, 255, 255),
}


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)

    current = pd.read_csv(ROOT / "outputs" / "recipe_comparison_165mm" / "wafer_recipe_summary.csv")
    ce = pd.read_csv(ROOT / "outputs" / "ceo2_preload_matrix" / "ce_preload_matrix_summary.csv")

    slides_md: list[str] = []

    add_title_slide(
        prs,
        "4H-SiC PVT Startup / Nucleation-Control Model",
        "What is implemented now, the equations used, and the reduced 165-mm wafer results",
        "Status deck | 2026-08-27",
        slides_md,
    )
    add_bullets_slide(
        prs,
        "Why We Built This",
        [
            "Goal: model the initial growth stage on a 165-mm, 4 degree offcut C-face 4H-SiC seed.",
            "Central question: where does step-flow consume arriving material, and where/when can new 2D nuclei form?",
            "The model separates reactor transport, surface/step kinetics, and polytype selection so the furnace recipe can be tested rather than assumed.",
            "Current status: reduced deterministic/proxy model is implemented; calibrated KMC and absolute polytype rates are not done yet.",
        ],
        slides_md,
    )
    add_bullets_slide(
        prs,
        "What We Have Already",
        [
            "Recipe parser and exponential pressure-ramp fit.",
            "Vallejos-Burgos 2026 graphite-buffered SiC(s)+C(graphite) source-vapor table.",
            "Species-resolved Si, SiC2, Si2C transport bookkeeping and elemental Si/C arrival calculation.",
            "Tairov near-interface composition relaxation kept separate from terrace surface diffusion.",
            "4 degree vicinal geometry, BCF perfect-sink terrace buildup, 2D integrated hazard, and 165-mm wafer mesh.",
            "Reduced recipe comparison, terrace-bunching sensitivity, spatial wafer maps, and a first CeO2/N2 wafer-preload sensitivity layer.",
        ],
        slides_md,
    )
    add_formula_slide(
        prs,
        "Recipe Boundary Condition",
        [
            ("Pressure fit", "P(t) = A exp(-t/tau)"),
            ("Fit values", "A = 567.89 Torr, tau = 25.43 min, R2_log = 0.999249"),
            ("Current ramp points", "600 -> 125 -> 35 -> 8 -> 2 Torr, spaced by 36 min"),
            ("Guardrail", "Use 1/P scaling only below about 20 Torr; above this, transport is unresolved continuum/convection + diffusion."),
        ],
        slides_md,
        image=ROOT / "outputs" / "current_vs_counterfactuals" / "pressure_histories.png",
    )
    add_formula_slide(
        prs,
        "Source Thermodynamics",
        [
            ("Reference state", "SiC(s) + C(graphite), with a_SiC = 1 and a_C = 1"),
            ("Species pressure", "p_i(T) = p0 exp[-Delta_r G_i0(T) / RT]"),
            ("2473 K table values", "p_Si = 96.24 Pa; p_SiC2 = 23.08 Pa; p_Si2C = 14.25 Pa"),
            ("Main correction", "Ar pressure changes delivery J_i, not equilibrium source Si/C at fixed T."),
        ],
        slides_md,
    )
    add_formula_slide(
        prs,
        "Species Bookkeeping",
        [
            ("Minimum species", "Si(g), SiC2(g), Si2C(g)"),
            ("Elemental Si arrival", "J_Si,atom = J_Si + J_SiC2 + 2 J_Si2C"),
            ("Elemental C arrival", "J_C,atom = 2 J_SiC2 + J_Si2C"),
            ("Carbon-limited SiC flux proxy", "J_SiC = min(J_Si,atom, J_C,atom)"),
        ],
        slides_md,
    )
    add_formula_slide(
        prs,
        "4 Degree Offcut Geometry",
        [
            ("Terrace width", "L = m_BL h_BL / tan(theta)"),
            ("4H bilayer height", "h_BL = 0.2513 nm"),
            ("1BL / 2BL / 4BL", "L = 3.595 / 7.19 / 14.38 nm"),
            ("165-mm wafer area", "A = pi(82.5 mm)^2 = 21,382 mm2 = 213.8 cm2"),
            ("Ideal 1BL step length", "A/L is about 5,900 km of step edge across the wafer"),
        ],
        slides_md,
    )
    add_formula_slide(
        prs,
        "BCF and Nucleation Hazard",
        [
            ("BCF perfect-sink buildup", "n_center - n_step = F L^2 / (8 D_s)"),
            ("Consequence", "2BL terraces give about 4x buildup; 4BL terraces give about 16x buildup."),
            ("2D nucleation barrier", "DeltaG*_alpha = pi beta_alpha^2 Omega_2D / Delta_mu_alpha"),
            ("Rate", "I_alpha = I0_alpha exp[-DeltaG*_alpha / kBT]"),
            ("Integrated hazard", "H_alpha = integral I_alpha(r,phi,t) dt; P = 1 - exp[-A_cell H_alpha]"),
        ],
        slides_md,
    )
    add_image_slide(
        prs,
        "Recipe Comparison: Exposure and Hazard",
        "Reduced proxy result. The current ramp enters the resolved <20 Torr window at about 92 min; instant/fast drops produce much larger low-pressure exposure. The linear-pressure-delayed case looks low-risk because it delays growth, not because it is proven better.",
        ROOT / "outputs" / "recipe_comparison_165mm" / "resolved_growth_exposure_by_recipe.png",
        slides_md,
        second_image=ROOT / "outputs" / "recipe_comparison_165mm" / "expected_foreign_nuclei_by_recipe.png",
    )
    add_recipe_table_slide(prs, current, slides_md)
    add_image_slide(
        prs,
        "Wafer Maps: What They Mean",
        "These maps are diagnostics from smooth radial proxy fields. Similar-looking maps are expected because hazards currently share the same BCF driver and uncalibrated polytype weights.",
        ROOT / "outputs" / "recipe_comparison_165mm" / "current" / "terrace_width_map.png",
        slides_md,
        second_image=ROOT / "outputs" / "recipe_comparison_165mm" / "current" / "nucleation_hazard_total.png",
    )
    add_bullets_slide(
        prs,
        "Sensitivity Results",
        [
            "Instant-drop/current foreign-hazard ratio in the one-at-a-time reduced sweep: min 10.9x, median 15.0x, max 24.8x.",
            "The ratio is sensitive to the assumed hazard nonlinearity and diffusive-transition pressure.",
            "Pure multiplicative rate scales mostly change absolute hazard, not the recipe ranking.",
            "Terrace bunching dominates absolute hazard: 1BL -> 4BL raises the current proxy hazard by about 256x under the current toy law.",
        ],
        slides_md,
        image=ROOT / "outputs" / "wafer_sensitivity" / "expected_foreign_nuclei_sensitivity.png",
    )
    add_formula_slide(
        prs,
        "CeO2 / N2 Wafer-Preload Model",
        [
            ("Why separate it", "CeO2 on the wafer is an initial surface-coverage problem, not only a vapor-source problem."),
            ("Coverage", "theta_Ce(r,phi,t) = theta0(r,phi) exp(-t/tau_deplete)"),
            ("Rate modifier", "I_alpha -> I_alpha exp[-DeltaG_chem,alpha(theta_Ce,N2) / kBT]"),
            ("Other knobs", "surface flux gain, step-capture gain, N2 timing, Ce x N macrostep penalty"),
            ("Caveat", "These are dimensionless sensitivity variables, not measured Ce concentrations."),
        ],
        slides_md,
    )
    add_ce_table_slide(prs, ce, slides_md)
    add_image_slide(
        prs,
        "CeO2 / N2 Matrix Plots",
        "Under the placeholder assumptions, light CeO2 barely moves the total proxy hazard. The deliberate high-Ce/high-N macrostep-stress case increases hazard, which is the failure mode to watch experimentally.",
        ROOT / "outputs" / "ceo2_preload_matrix" / "expected_foreign_nuclei_by_condition.png",
        slides_md,
        second_image=ROOT / "outputs" / "ceo2_preload_matrix" / "ceo2_preload_minimal_n2" / "ce_preload_coverage_initial.png",
    )
    add_bullets_slide(
        prs,
        "What Is Not Done Yet",
        [
            "No calibrated absolute 3C/4H/6H nucleation rates.",
            "No real multicomponent Stefan-Maxwell/CFD transport field.",
            "No calibrated surface Si/C evolution or AFM-calibrated step relaxation.",
            "No production KMC morphology ensemble and no A/B/C polytype KMC statistics.",
            "No validated CeO2 thermochemistry or measured Ce surface coverage.",
            "No uncertainty-banded recipe optimization.",
        ],
        slides_md,
    )
    add_bullets_slide(
        prs,
        "How This Helps the Furnace Runs",
        [
            "It forces clean experimental comparisons: same P/T recipe, vary CeO2 and N2 without also changing transport.",
            "It tells us which measurements matter first: AFM terrace/step widths, 2D island density, macrosteps, Raman/XRD polytype maps, SIMS/XPS Ce and N profiles.",
            "It gives a scale-up metric: tiny local nucleation rates can still matter over 213.8 cm2.",
            "It defines failure modes before the run: Ce helps only as a surface-active stabilizer, or Ce x N causes step pinning/macrosteps.",
        ],
        slides_md,
    )
    add_bullets_slide(
        prs,
        "Recommended Next Model Work",
        [
            "Replace the toy polytype weights with Shiramomo/Kakimoto 2D thermodynamic terms for C-face 4H/6H.",
            "Add a time-resolved surface Si/C state instead of final-flux proxies.",
            "Add a step-relaxation state calibrated to AFM from interrupted runs.",
            "Use CeO2/N2 experiments to fit only observable modifiers: island density, terrace width, macrostep density, and polytype fraction.",
            "Keep periodic DFT out of the critical path unless a specific small calculation is needed to interpret an experimental trend.",
        ],
        slides_md,
    )

    prs.save(PPTX)
    OUTLINE.write_text("\n\n".join(slides_md), encoding="utf-8")
    print(PPTX)
    print(OUTLINE)


def add_bg(slide) -> None:
    fill = slide.background.fill
    fill.solid()
    fill.fore_color.rgb = COLORS["bg"]


def add_title(slide, title: str) -> None:
    box = slide.shapes.add_textbox(Inches(0.55), Inches(0.25), Inches(12.2), Inches(0.55))
    p = box.text_frame.paragraphs[0]
    p.text = title
    p.font.size = Pt(24)
    p.font.bold = True
    p.font.color.rgb = COLORS["ink"]


def add_footer(slide) -> None:
    line = slide.shapes.add_shape(1, Inches(0.55), Inches(7.08), Inches(12.2), Inches(0.01))
    line.fill.solid()
    line.fill.fore_color.rgb = COLORS["line"]
    line.line.color.rgb = COLORS["line"]
    box = slide.shapes.add_textbox(Inches(0.55), Inches(7.12), Inches(12.2), Inches(0.22))
    p = box.text_frame.paragraphs[0]
    p.text = "SiC PVT nucleation-control model | reduced-model status"
    p.font.size = Pt(8)
    p.font.color.rgb = COLORS["muted"]


def add_title_slide(prs, title: str, subtitle: str, date: str, slides_md: list[str]) -> None:
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_bg(slide)
    box = slide.shapes.add_textbox(Inches(0.7), Inches(1.35), Inches(11.8), Inches(1.5))
    p = box.text_frame.paragraphs[0]
    p.text = title
    p.font.size = Pt(34)
    p.font.bold = True
    p.font.color.rgb = COLORS["ink"]
    p.alignment = PP_ALIGN.LEFT

    sub = slide.shapes.add_textbox(Inches(0.75), Inches(3.05), Inches(9.8), Inches(0.8))
    p = sub.text_frame.paragraphs[0]
    p.text = subtitle
    p.font.size = Pt(18)
    p.font.color.rgb = COLORS["muted"]

    tag = slide.shapes.add_textbox(Inches(0.75), Inches(5.8), Inches(5.5), Inches(0.35))
    p = tag.text_frame.paragraphs[0]
    p.text = date
    p.font.size = Pt(13)
    p.font.color.rgb = COLORS["accent"]
    slides_md.append(f"# {title}\n\n{subtitle}\n\n{date}")


def add_bullets_slide(prs, title: str, bullets: list[str], slides_md: list[str], image: Path | None = None) -> None:
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_bg(slide)
    add_title(slide, title)
    add_footer(slide)
    width = Inches(6.3 if image and image.exists() else 11.7)
    box = slide.shapes.add_textbox(Inches(0.75), Inches(1.05), width, Inches(5.7))
    tf = box.text_frame
    tf.word_wrap = True
    tf.clear()
    for idx, bullet in enumerate(bullets):
        p = tf.paragraphs[0] if idx == 0 else tf.add_paragraph()
        p.text = bullet
        p.level = 0
        p.font.size = Pt(17)
        p.font.color.rgb = COLORS["ink"]
        p.space_after = Pt(8)
    if image and image.exists():
        add_picture_fit(slide, image, Inches(7.35), Inches(1.15), Inches(5.3), Inches(5.55))
    slides_md.append(md_slide(title, bullets))


def add_formula_slide(prs, title: str, rows: list[tuple[str, str]], slides_md: list[str], image: Path | None = None) -> None:
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_bg(slide)
    add_title(slide, title)
    add_footer(slide)
    left_width = Inches(6.2 if image and image.exists() else 11.8)
    y = 1.05
    for label, formula in rows:
        lab = slide.shapes.add_textbox(Inches(0.75), Inches(y), Inches(2.2), Inches(0.35))
        p = lab.text_frame.paragraphs[0]
        p.text = label
        p.font.size = Pt(11)
        p.font.bold = True
        p.font.color.rgb = COLORS["accent"]
        fbox = slide.shapes.add_textbox(Inches(0.75), Inches(y + 0.30), left_width, Inches(0.55))
        p = fbox.text_frame.paragraphs[0]
        p.text = formula
        p.font.size = Pt(17)
        p.font.color.rgb = COLORS["ink"]
        y += 0.92
    if image and image.exists():
        add_picture_fit(slide, image, Inches(7.25), Inches(1.15), Inches(5.55), Inches(5.35))
    slides_md.append(md_slide(title, [f"**{a}:** {b}" for a, b in rows]))


def add_image_slide(prs, title: str, note: str, image: Path, slides_md: list[str], second_image: Path | None = None) -> None:
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_bg(slide)
    add_title(slide, title)
    add_footer(slide)
    note_box = slide.shapes.add_textbox(Inches(0.75), Inches(0.86), Inches(11.8), Inches(0.55))
    p = note_box.text_frame.paragraphs[0]
    p.text = note
    p.font.size = Pt(12.5)
    p.font.color.rgb = COLORS["muted"]
    if second_image and second_image.exists():
        add_picture_fit(slide, image, Inches(0.75), Inches(1.55), Inches(5.9), Inches(5.3))
        add_picture_fit(slide, second_image, Inches(6.85), Inches(1.55), Inches(5.9), Inches(5.3))
    else:
        add_picture_fit(slide, image, Inches(1.05), Inches(1.5), Inches(11.25), Inches(5.35))
    slides_md.append(md_slide(title, [note, f"Image: `{image.relative_to(ROOT)}`"]))


def add_recipe_table_slide(prs, df: pd.DataFrame, slides_md: list[str]) -> None:
    fields = [
        ("instant_drop", "Instant drop"),
        ("fast_exponential_tau5", "Tau 5 min"),
        ("current", "Current"),
        ("slow_exponential_tau60", "Tau 60 min"),
        ("current_with_2torr_hold", "Current + hold"),
    ]
    rows = []
    for key, label in fields:
        r = df[df["recipe"] == key].iloc[0]
        rows.append(
            [
                label,
                f"{r['time_to_20_torr_min']:.1f}",
                f"{r['resolved_diffusive_window_min']:.1f}",
                f"{r['resolved_growth_exposure_proxy']:.2e}",
                f"{r['expected_foreign_nuclei']:.2e}",
            ]
        )
    add_table_slide(
        prs,
        "Key 165-mm Recipe Metrics",
        ["Recipe", "t to 20 Torr (min)", "<20 Torr min", "Growth exposure proxy", "Foreign nuclei proxy"],
        rows,
        "Absolute nuclei are proxy values. Relative comparisons are more meaningful at this stage.",
        slides_md,
    )


def add_ce_table_slide(prs, df: pd.DataFrame, slides_md: list[str]) -> None:
    rows = []
    for _, r in df.iterrows():
        label = str(r["condition"]).replace("_", " ")
        rows.append(
            [
                label,
                f"{r['mean_Ce_preload_coverage_initial']:.2f}",
                f"{r['N2_activity_final_proxy']:.1f}",
                f"{r['expected_foreign_nuclei']:.2e}",
                f"{r['expected_total_nuclei']:.2e}",
            ]
        )
    add_table_slide(
        prs,
        "CeO2 / N2 Matrix: Reduced Outputs",
        ["Condition", "Initial Ce proxy", "N2 final", "Foreign nuclei proxy", "Total nuclei proxy"],
        rows,
        "This is a sensitivity matrix, not a calibrated Ce prediction.",
        slides_md,
        font_size=9.5,
    )


def add_table_slide(
    prs,
    title: str,
    headers: list[str],
    rows: list[list[str]],
    note: str,
    slides_md: list[str],
    font_size: float = 10.5,
) -> None:
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_bg(slide)
    add_title(slide, title)
    add_footer(slide)
    table = slide.shapes.add_table(len(rows) + 1, len(headers), Inches(0.55), Inches(1.15), Inches(12.25), Inches(4.8)).table
    widths = [2.6, 2.0, 1.5, 2.55, 2.3]
    if len(headers) == 5:
        for col, width in enumerate(widths):
            table.columns[col].width = Inches(width)
    for col, header in enumerate(headers):
        cell = table.cell(0, col)
        cell.text = header
        style_cell(cell, bold=True, color=COLORS["white"], fill=COLORS["accent"], size=font_size)
    for row_idx, row in enumerate(rows, start=1):
        for col, value in enumerate(row):
            cell = table.cell(row_idx, col)
            cell.text = value
            fill = RGBColor(255, 255, 255) if row_idx % 2 else RGBColor(238, 243, 241)
            style_cell(cell, bold=False, color=COLORS["ink"], fill=fill, size=font_size)
    nbox = slide.shapes.add_textbox(Inches(0.75), Inches(6.1), Inches(11.8), Inches(0.5))
    p = nbox.text_frame.paragraphs[0]
    p.text = note
    p.font.size = Pt(12)
    p.font.color.rgb = COLORS["muted"]
    slides_md.append(md_slide(title, [note] + [" | ".join(headers)] + [" | ".join(r) for r in rows]))


def style_cell(cell, *, bold: bool, color: RGBColor, fill: RGBColor, size: float) -> None:
    cell.fill.solid()
    cell.fill.fore_color.rgb = fill
    for paragraph in cell.text_frame.paragraphs:
        paragraph.alignment = PP_ALIGN.LEFT
        for run in paragraph.runs:
            run.font.size = Pt(size)
            run.font.bold = bold
            run.font.color.rgb = color


def add_picture_fit(slide, image: Path, x, y, w, h) -> None:
    # python-pptx preserves aspect ratio when only width or height is supplied.
    # Most generated figures are 16:9-ish; fitting by width works cleanly here.
    slide.shapes.add_picture(str(image), x, y, width=w)


def md_slide(title: str, bullets: list[str]) -> str:
    body = "\n".join(f"- {textwrap.fill(b, width=100)}" for b in bullets)
    return f"## {title}\n\n{body}"


if __name__ == "__main__":
    main()
