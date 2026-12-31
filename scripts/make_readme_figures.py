"""Write the README schematics (SVG) to docs/img/. Curves are computed from the model's own relations.

    python scripts/make_readme_figures.py
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "docs" / "img"
INK, MUTE, LINE = "#1f2937", "#6b7280", "#d1d5db"
HEAT, GROW, SI, SI2C, SIC2, FACET, BAD, SEL = "#f97316", "#10b981", "#7c3aed", "#0891b2", "#d97706", "#eab308", "#ef4444", "#2563eb"
FONT = "font-family='system-ui,-apple-system,Segoe UI,Roboto,sans-serif'"


def svg(w, h, body, title):
    return (f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {w} {h}' width='{w}' height='{h}' {FONT} font-size='14' role='img' aria-label='{title}'>"
            f"<title>{title}</title><rect width='{w}' height='{h}' rx='14' fill='#ffffff'/>"
            "<defs><marker id='ar' viewBox='0 0 10 10' refX='9' refY='5' markerWidth='7' markerHeight='7' orient='auto-start-reverse'><path d='M0,0 L10,5 L0,10 z' fill='context-stroke'/></marker></defs>"
            f"{body}</svg>")


def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def text(x, y, s, size=14, fill=INK, weight=400, anchor="start", style=""):
    s = esc(s)
    return f"<text x='{x:.1f}' y='{y:.1f}' font-size='{size}' fill='{fill}' font-weight='{weight}' text-anchor='{anchor}' {style}>{s}</text>"


def box(x, y, w, h, title, lines, color=SEL, fill="#f8fafc"):
    out = [f"<rect x='{x}' y='{y}' width='{w}' height='{h}' rx='10' fill='{fill}' stroke='{color}' stroke-width='1.6'/>",
           f"<rect x='{x}' y='{y}' width='6' height='{h}' rx='3' fill='{color}'/>", text(x + 16, y + 24, title, 15, INK, 650)]
    for k, s in enumerate(lines):
        out.append(text(x + 16, y + 46 + 19 * k, s, 12.5, MUTE))
    return "".join(out)


def arrow(x1, y1, x2, y2, color=INK, width=1.6, dash=""):
    d = f" stroke-dasharray='{dash}'" if dash else ""
    return f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='{color}' stroke-width='{width}' marker-end='url(#ar)'{d}/>"


def path(pts, color=INK, width=1.6, fill="none", dash="", close=False):
    d = "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in pts) + (" Z" if close else "")
    da = f" stroke-dasharray='{dash}'" if dash else ""
    return f"<path d='{d}' stroke='{color}' stroke-width='{width}' fill='{fill}'{da}/>"


# ---------------------------------------------------------------- 1. architecture
def architecture():
    b = [text(28, 40, "From a furnace drawing to atoms: one chain of physics", 20, INK, 700),
         text(28, 62, "Every arrow passes computed numbers, not assumptions; the browser studio runs the same engine as Python.", 13, MUTE)]
    b.append(box(28, 90, 230, 150, "Your furnace", ["DXF half-section → furnace.json", "regions, materials, roles", "coil, pyrometers, recipe", "(plug and play, any geometry)"], MUTE))
    b.append(box(300, 90, 330, 170, "Furnace solver  (sic_pvt.reactor)", ["induction: ψ = rA_φ, eddy-current heating", "heat: implicit FV + PID + felt ageing", "S2S radiosity in the growth cavity", "Si, Si₂C, SiC₂ transport + Stefan flow", "porous source bed: graphitization, plate", "polycrystal + wall siliconization"], HEAT))
    b.append(box(672, 90, 400, 150, "Growth front (per ring, every output)", ["T, σ = √(p_Si p_SiC₂ / eq) − 1, growth rate", "a_C, a_Si: C-rich (inclusions) / Si-rich (droplets)", "axial gradient in the crystal, wall S (edge)", "boule thickness h(r, t)"], GROW))
    b.append(box(28, 300, 330, 170, "Boule & facet map (r, φ)", ["local tilt tan θ = |tan θ₀ x̂ − ∇h|", "Brice facet: (0001) cut lagging δ", "terraces: h_BL/tan θ (flank), 19 r* (facet)", "2D hazard H_α = ∫ J_α dt per polytype", "nucleation margin, seed-edge guardrail"], FACET))
    b.append(box(386, 300, 330, 170, "Morphology (nm–µm)", ["BCF step train, 4H step pairing", "step bunching, terrace spread", "facet growth spiral, 0.5 nm arms", "CNT island size N*, barrier ΔG*"], SI2C))
    b.append(box(744, 300, 328, 170, "Atoms (Å)", ["4H lattice KMC: Si + C sublattices", "registry KMC: 4H vs faulted islands", "polytypes 2H/3C/4H/6H/15R", "real bond length 1.89 Å, h/k sites"], SI))
    for x1, y1, x2, y2 in ((258, 165, 298, 165), (630, 165, 670, 165), (872, 240, 193, 298), (872, 240, 551, 298), (872, 240, 908, 298)):
        b.append(arrow(x1, y1, x2, y2, MUTE))
    b.append(arrow(358, 385, 384, 385, MUTE)); b.append(arrow(716, 385, 742, 385, MUTE))
    b.append(f"<rect x='28' y='496' width='1044' height='44' rx='10' fill='#fff7ed' stroke='{HEAT}'/>")
    b.append(text(48, 523, "Calibration: GP surrogate of the pyrometer readings → sensitivity sweep → Metropolis posterior of material parameters vs furnace logs (Taucher 2024).", 13, INK))
    b.append(f"<rect x='28' y='552' width='1044' height='44' rx='10' fill='#f1f5f9' stroke='{LINE}'/>")
    b.append(text(48, 579, "Python engine  ≡  browser engine (studio/src/engine): same equations, same discretisation; parity tests agree to ~1e-9 on boule, facet, source bed, polycrystal.", 13, INK))
    return svg(1100, 616, "".join(b), "Model architecture")


# ---------------------------------------------------------------- 2. furnace physics
def furnace():
    b = [text(28, 38, "Inside the hot zone: what each part of the furnace model solves", 19, INK, 700)]
    X0, Y0 = 90, 70                                      # axis at X0
    def rect(x, y, w, h, fill, stroke="none"):
        return f"<rect x='{X0 + x}' y='{Y0 + y}' width='{w}' height='{h}' fill='{fill}' stroke='{stroke}'/>"
    b.append(f"<line x1='{X0}' y1='{Y0 - 10}' x2='{X0}' y2='{Y0 + 470}' stroke='{MUTE}' stroke-dasharray='6 4'/>")
    b.append(text(X0 - 6, Y0 + 486, "axis", 11, MUTE, anchor="end"))
    b.append(rect(0, 0, 330, 470, "#f3e8d0"))                          # felt
    b.append(rect(0, 40, 270, 390, "#6b7280"))                         # crucible
    b.append(rect(0, 60, 250, 350, "#ffffff"))                         # inside
    b.append(rect(0, 290, 250, 120, "#e8d9a8"))                        # source powder
    b.append(rect(0, 60, 190, 14, "#2f5d3a"))                          # seed
    dome = [(X0 + x, Y0 + 74 + 38 * (1 - (x / 190) ** 2)) for x in np.linspace(0, 190, 40)]
    b.append(path([(X0, Y0 + 74)] + dome + [(X0 + 190, Y0 + 74)], "#1f7a4d", 1.4, "#3fae78", close=True))
    for k in range(9):                                                   # coil
        b.append(f"<circle cx='{X0 + 370}' cy='{Y0 + 80 + 38 * k}' r='11' fill='#d08a3a' stroke='#8a5a22'/>")
    b.append(text(X0 + 360, Y0 + 52, "RF coil", 13, "#8a5a22", 600, "middle"))
    b.append(text(X0 - 60, Y0 + 500, "Coil: −∂_r((1/r)∂_rψ) − ∂_z((1/r)∂_zψ) + jωμ₀σψ/r = μ₀J_φ, ψ = rA_φ; Joule heat q = ½σω²|ψ/r|² in the graphite skin.", 12, MUTE))
    b.append(text(X0 - 60, Y0 + 518, "Walls: SiC + C where Si deposits (Si uptake); bare graphite elsewhere (corrodes, releases C); Si leaks through.", 12, MUTE))
    b.append(text(X0 + 280, Y0 + 30, "felt (aged k)", 12, "#8a6d2a"))
    b.append(text(X0 + 16, Y0 + 400, "SiC powder source (SiC + C)", 13, "#6b5a1f", 600))
    b.append(text(X0 + 16, Y0 + 56, "seed + boule (C-face, 4° off)", 12, "#ffffff", 600))
    # vapour arrows
    for k, (c, lab) in enumerate(((SI, "Si"), (SI2C, "Si₂C"), (SIC2, "SiC₂"))):
        x = X0 + 40 + 55 * k
        b.append(arrow(x, Y0 + 285, x + 8, Y0 + 130, c, 2.2)); b.append(text(x + 10, Y0 + 210, lab, 13, c, 650))
    # S2S rays
    for (x1, y1, x2, y2) in ((230, 280, 120, 118), (245, 150, 30, 270), (60, 285, 240, 200)):
        b.append(arrow(X0 + x1, Y0 + y1, X0 + x2, Y0 + y2, HEAT, 1.4, "5 4"))
    b.append(text(X0 + 165, Y0 + 168, "S2S radiosity", 12, HEAT, 650))
    b.append(arrow(X0 + 120, Y0 + 40, X0 + 120, Y0 - 8, HEAT, 1.8)); b.append(text(X0 + 128, Y0 - 2, "heat to the lid → pyrometer (PID)", 12, HEAT))
    # equations panel
    ex, ey = 640, 70
    b.append(f"<rect x='{ex}' y='{ey}' width='432' height='420' rx='12' fill='#f8fafc' stroke='{LINE}'/>")
    eq = [("Heat", "ρc ∂T/∂t = ∇·(k∇T) + q_ind + S2S links"), ("", "cavity: gray-diffuse radiosity between ring faces"), ("", "K = (I − F)(I − (I − E)F)⁻¹ E, F ray-traced"),
          ("Vapour", "∇·(D_i ∇p_i / ((1 − x_v) RT)) = 0   (Stefan factor)"), ("", "D_i: Chapman–Enskog in Ar  (or Kaldis)"),
          ("Surfaces", "J_i = α (p_i − p_i*) / √(2π M_i RT)  (Hertz–Knudsen)"), ("", "p_i* = p_i,eq(T) · a_C^(c_i − s_i)"),
          ("Crystal", "Σ (s_i − c_i) J_i = 0  →  a_C in [a_C,min, 1]"), ("", "a_C = 1: C-rich;  a_C = a_C,min: Si-rich"),
          ("Rate", "G = min(J_Si, J_C) · M_SiC / ρ_SiC"), ("σ", "σ = √(p_Si p_SiC₂ / (p_Si,eq p_SiC₂,eq)) − 1"),
          ("Source", "Vallejos-Burgos et al. 2026, SiC + C reference")]
    for k, (h, s) in enumerate(eq):
        if h:
            b.append(text(ex + 18, ey + 34 + 32 * k, h, 13, INK, 700))
        b.append(text(ex + 92, ey + 34 + 32 * k, s, 12.5, INK))
    return svg(1100, 600, "".join(b), "Furnace physics")


# ---------------------------------------------------------------- 3. facet
def facet():
    b = [text(28, 38, "Why a facet forms off-centre, and why 2D nucleation lives there", 19, INK, 700),
         text(28, 60, "Section along the off-cut plane (φ = 0 / 180°); heights ×4 for clarity. Same relations as nucleation_map.py.", 13, MUTE)]
    R, h0, t0, delta = 76.0, 14.0, math.tan(math.radians(4.0)), 3.5
    x = np.linspace(-R, R, 400)
    h = h0 * (1 - (x / R) ** 2)
    hc = h - t0 * x                           # height along c
    fac = hc >= hc.max() - delta
    X = lambda v: 70 + (v + R) / (2 * R) * 600
    Y = lambda z: 400 - z * 4 * 3.2 / 1.0 * 1.0 * 0.62 * 4 / 4
    # basal planes: z = t0·x + const
    for c0 in np.arange(-10, 30, 2.4):
        b.append(path([(X(-R), Y(c0 - t0 * R)), (X(R), Y(c0 + t0 * R))], "#e5e7eb", 1))
    # facet plane
    xf = x[fac]
    zf = (hc.max() - delta) + t0 * xf
    b.append(path([(X(-R), 400)] + [(X(v), Y(z)) for v, z in zip(x, np.where(fac, (hc.max() - delta) + t0 * x, h))] + [(X(R), 400)], "#1f7a4d", 1.6, "#d1f2e1", close=True))
    b.append(path([(X(v), Y(z)) for v, z in zip(x, h)], "#1f7a4d", 1.2, dash="4 3"))
    b.append(path([(X(v), Y(z)) for v, z in zip(xf, zf)], FACET, 4))
    xt = -t0 * R ** 2 / (2 * h0)
    b.append(f"<circle cx='{X(xt):.1f}' cy='{Y(h0 * (1 - (xt / R) ** 2)):.1f}' r='5' fill='{BAD}'/>")
    b.append(text(X(xt) - 8, Y(h0) - 52, "tangent point: |dh/dr| = tan 4°", 12.5, BAD, 600, "middle"))
    b.append(text(X(xf.mean()), Y(zf.max()) - 20, f"(000-1) facet, lag δ = {delta} mm", 13, "#a16207", 700, "middle"))
    b.append(text(X(R) - 4, Y(1.5) - 6, "vicinal flank: steps from the off-cut", 12.5, "#1f7a4d", 600, "end"))
    b.append(text(X(-R) + 4, 424, "← up-step side (φ = 180°)", 12.5, MUTE))
    b.append(text(X(R), 424, "off-cut direction [11-20] (φ = 0) →", 12.5, MUTE, anchor="end"))
    b.append(text(X(-R) + 4, 444, "grey lines: (0001) basal planes, tilted 4° to the seed", 12, MUTE))
    # right: equations
    ex, ey = 700, 90
    b.append(f"<rect x='{ex}' y='{ey}' width='372' height='360' rx='12' fill='#f8fafc' stroke='{LINE}'/>")
    rows = [("local tilt", "tan θ = |tan θ₀ x̂ − ∇h|"), ("flank terraces", "L = h_BL / tan θ  (3.6 nm at 4°)"), ("facet steps", "λ_sp = 19 r*,  r* = βΩ₂/Δμ  (spirals)"),
            ("facet σ", "σ_f = √(σ_v σ₁),  σ₁ = 19βΩ₂ / (2 x_s kT)"), ("lag", "δ = (σ_f − σ_v) / (dσ/dT · G_T,crystal)"), ("facet", "h_c ≥ max h_c − δ,  h_c = h − tan θ₀ x"),
            ("2D rate", "J_α = n₁ ω* Z exp(−ΔG*_α/kT) on σ_s(x)"), ("margin", "σ_f / σ_onset(1 nucleus / facet / h)")]
    for k, (a, s) in enumerate(rows):
        b.append(text(ex + 16, ey + 34 + 40 * k, a, 12.5, MUTE, 600)); b.append(text(ex + 16, ey + 52 + 40 * k, s, 13, INK))
    return svg(1100, 470, "".join(b), "Facet formation")


# ---------------------------------------------------------------- 4. BCF + CNT
def bcf_cnt():
    b = [text(28, 38, "Adatoms on a terrace, and the island that has to beat the edge energy", 19, INK, 700)]
    xs = 20.0
    ox, oy, W, H = 70, 90, 440, 280
    b.append(f"<rect x='{ox}' y='{oy}' width='{W}' height='{H}' fill='#ffffff' stroke='{LINE}'/>")
    for L, c, lab in ((3.6, GROW, "flank, L = 3.6 nm"), (40.0, SI2C, "L = 2x_s = 40 nm"), (209.0, FACET, "facet spiral, L ≈ 210 nm")):
        u = np.linspace(0, 1, 200)
        s = 1 - np.cosh((u - 0.5) * L / xs) / math.cosh(L / (2 * xs))
        b.append(path([(ox + W * a, oy + H - H * v) for a, v in zip(u, s)], c, 2.4))
        b.append(text(ox + W * 0.5, oy + H - H * s.max() + (18 if s.max() > 0.9 else -8), lab, 12.5, c, 650, "middle"))
    b.append(text(ox, oy + H + 22, "lower step", 12, MUTE)); b.append(text(ox + W, oy + H + 22, "upper step", 12, MUTE, anchor="end"))
    b.append(text(ox + W / 2, oy + H + 22, "position across the terrace (scaled to L)", 12, MUTE, anchor="middle"))
    b.append(text(ox - 10, oy + 6, "σ_v", 12, MUTE, anchor="end")); b.append(text(ox - 10, oy + H, "0", 12, MUTE, anchor="end"))
    b.append(text(ox, oy - 14, "σ_s(x)/σ_v = 1 − cosh((x − L/2)/x_s) / cosh(L/2x_s)   (BCF, x_s = 20 nm)", 13, INK))
    # CNT
    ox2 = 580
    b.append(f"<clipPath id='cp'><rect x='{ox2}' y='{oy}' width='{W + 50}' height='{H}'/></clipPath>")
    b.append(f"<rect x='{ox2}' y='{oy}' width='{W + 50}' height='{H}' fill='#ffffff' stroke='{LINE}'/>")
    beta, om = 1.0, 1.0
    r = np.linspace(0, 4.2, 300)
    z0 = oy + H - 70
    b.append(f"<line x1='{ox2}' y1='{z0}' x2='{ox2 + W + 50}' y2='{z0}' stroke='{LINE}'/>")
    b.append(text(ox2 + W + 44, z0 - 6, "ΔG = 0", 11, MUTE, anchor="end"))
    for dmu, c, lab, dx in ((1.0, GROW, "4H continuation", -150), (0.86, BAD, "faulted (6H/3C): Δμ − Ω₂Δσ", 14)):
        g = 2 * math.pi * r * beta - math.pi * r ** 2 * dmu / om
        rs = beta * om / dmu
        sc = lambda v: z0 - v * 22
        b.append(f"<g clip-path='url(#cp)'>" + path([(ox2 + 10 + rr * 110, sc(v)) for rr, v in zip(r, g)], c, 2.4) + "</g>")
        b.append(f"<circle cx='{ox2 + 10 + rs * 110:.1f}' cy='{sc(math.pi * beta ** 2 * om / dmu):.1f}' r='4.5' fill='{c}'/>")
        b.append(text(ox2 + 10 + rs * 110 + dx, sc(math.pi * beta ** 2 * om / dmu) - 12, lab, 12.5, c, 650))
    b.append(text(ox2, oy - 14, "ΔG(r) = 2πrβ − πr²Δμ/Ω₂,   ΔG* = πβ²Ω₂/Δμ,   r* = βΩ₂/Δμ", 13, INK))
    b.append(text(ox2 + 10, oy + H + 22, "island radius r (scaled)", 12, MUTE))
    b.append(text(ox2 + W + 40, oy + H + 22, "dots: critical nucleus r*, ΔG*", 12, MUTE, anchor="end"))
    return svg(1100, 410, "".join(b), "BCF terraces and 2D nucleation")


# ---------------------------------------------------------------- 5. stacking
def stacking():
    b = [text(28, 38, "4H stacking, step heights, and what a faulted island is", 19, INK, 700)]
    seq, hk = "ABCBABCB", ["h", "k", "h", "k", "h", "k", "h", "k"]
    off = {"A": 0, "B": 1, "C": 2}
    ox, oy, dz = 90, 400, 40
    for k, L in enumerate(seq):
        y = oy - k * dz
        Lb = seq[k - 1] if k else "B"
        xl, xu = ox + 40 * off[Lb], ox + 40 * off[L]
        b.append(f"<line x1='{xl}' y1='{y + 10}' x2='{xu}' y2='{y}' stroke='{MUTE}' stroke-width='2'/>")
        if k:
            b.append(f"<line x1='{xl}' y1='{y + 10}' x2='{xl}' y2='{y + dz}' stroke='{MUTE}' stroke-width='2'/>")
        b.append(f"<circle cx='{xl}' cy='{y + 10}' r='7' fill='#3a3f47'/><circle cx='{xu}' cy='{y}' r='9' fill='#e3c06a' stroke='#a8852f'/>")
        b.append(text(ox + 140, y + 5, f"{L}   {hk[k]}", 14, "#a16207" if hk[k] == "h" else SEL, 650))
    b.append(text(ox + 186, oy + 5, "← stacking letter, site", 12, MUTE))
    for (k0, k1, lab) in ((0, 1, "0.25 nm  (1 bilayer)"), (0, 2, "0.50 nm  (½ c, the C-facet steps)"), (0, 4, "1.005 nm  (c, one 1c TSD turn)")):
        x = ox + 300 + 46 * (k1 > 1) + 46 * (k1 > 2)
        b.append(f"<line x1='{x}' y1='{oy - k0 * dz + 5}' x2='{x}' y2='{oy - k1 * dz + 5}' stroke='{INK}' stroke-width='1.4'/>")
        b.append(text(x + 8, oy - k1 * dz + 10, lab, 12, INK))
    b.append(text(ox - 40, oy + 40, "Si (gold) on top in each bilayer here; on the C-face the roles flip. Si–C 1.89 Å.", 12, MUTE))
    # top view honeycomb
    tx, ty, a = 640, 120, 34
    for j in range(7):
        for i in range(8):
            cx, cy = tx + (i + 0.5 * j) * a, ty + j * a * math.sqrt(3) / 2
            b.append(f"<circle cx='{cx:.1f}' cy='{cy:.1f}' r='5' fill='#9ca3af'/>")
            for f, c in ((1 / 3, GROW), (2 / 3, BAD)):
                hx, hy = tx + (i + f + 0.5 * (j + f)) * a, ty + (j + f) * a * math.sqrt(3) / 2
                inside_c = (i - 2) ** 2 + (j - 3) ** 2 <= 2.2 and f < 0.5
                inside_f = (i - 5.5) ** 2 + (j - 2) ** 2 <= 1.6 and f > 0.5
                if inside_c or inside_f:
                    b.append(f"<circle cx='{hx:.1f}' cy='{hy:.1f}' r='8' fill='{c}' opacity='0.9'/>")
                else:
                    b.append(f"<circle cx='{hx:.1f}' cy='{hy:.1f}' r='2.4' fill='{c}' opacity='0.45'/>")
    b.append(text(tx, ty - 26, "Top view of the B layer: two kinds of hollow", 14, INK, 650))
    b.append(text(tx, ty + 270, "grey: B atoms below;  mint: A hollows → ABCB|A (4H continues)", 12.5, INK))
    b.append(text(tx, ty + 290, "red: C hollows → ABCB|C, a stacking fault (6H/3C/15R seed)", 12.5, INK))
    b.append(text(tx, ty + 310, "hollows are a/√3 apart: adatoms hop between them,", 12, MUTE))
    b.append(text(tx, ty + 328, "and an island blocks the other registry next to it", 12, MUTE))
    return svg(1100, 470, "".join(b), "SiC stacking and island registry")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for name, fn in (("architecture", architecture), ("furnace_physics", furnace), ("facet", facet), ("bcf_cnt", bcf_cnt), ("stacking", stacking)):
        (OUT / f"{name}.svg").write_text(fn())
        print("wrote", OUT / f"{name}.svg")


if __name__ == "__main__":
    main()
