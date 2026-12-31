#!/usr/bin/env python3
"""Bundle the studio into one self-contained HTML file.

    python scripts/build_studio.py                      # → studio/dist/SiC_Growth_Studio.html (public examples)
    python scripts/build_studio.py --include-private -o /tmp/studio_private.html
                                                         # also embeds furnaces/private/* (never commit that build)
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from sic_pvt.reactor.spec import load_spec, spec_segments  # noqa: E402

SRC = ROOT / "studio" / "src"
MICRO = ["steps.js", "kmc.js", "island.js", "polytype.js"]
ENGINE = ["geometry.js", "physics.js", "radiation.js", "nucleation.js", "bed.js", "furnace.js", "engine.js"]
THREE = ["three.min.js", "CopyShader.js", "LuminosityHighPassShader.js", "Pass.js", "MaskPass.js", "EffectComposer.js",
         "RenderPass.js", "ShaderPass.js", "UnrealBloomPass.js", "OrbitControls.js"]


def embedded_spec(path: Path) -> dict:
    spec = load_spec(path)
    segs = spec_segments(spec)
    out = {k: v for k, v in spec.items() if not k.startswith("_")}
    out["geometry"] = {**{k: v for k, v in spec["geometry"].items() if k not in ("dxf", "dxf_text", "segments", "extra_segments")},
                       "segments": [[round(float(x), 6) for x in s] for s in segs], "drop_frame": False}
    return out


def collect(include_private: bool) -> list[dict]:
    items = []
    bases = [ROOT / "furnaces" / "private"] if include_private else []
    bases.append(ROOT / "furnaces" / "examples")
    for base in bases:
        for p in sorted(base.glob("*/furnace.json"), reverse=True):     # generic_150mm before comsol_demo_60mm
            item = {"spec": embedded_spec(p), "source": base.name}
            logs = sorted(p.parent.glob("log_*.json"))
            if logs:
                L = json.loads(logs[0].read_text())
                item["log"] = {k: L[k] for k in ("t", "kw", "pyro", "sp", "torr") if k in L}
            items.append(item)
    return items


def build(include_private: bool, out: Path) -> Path:
    html = (SRC / "index.html").read_text()
    engine = "\n".join((SRC / "engine" / f).read_text() for f in ENGINE)
    app = (SRC / "app.js").read_text().replace("%%PLAY%%", (SRC / "play.js").read_text()).replace("%%VIEWS%%", (SRC / "views.js").read_text())
    micro = "\n".join((SRC / "micro" / f).read_text() for f in MICRO)
    kmc = (SRC / "micro" / "kmc.js").read_text()
    vendor = ROOT / "studio" / "vendor" / "three-r147"
    three = "/* three.js r147, MIT licence (studio/vendor/three-r147/LICENSE) */\n" + "\n".join((vendor / f).read_text() for f in THREE)
    scene = (SRC / "scene3d.js").read_text()
    notes = (SRC / "notes.html").read_text()
    examples = json.dumps(collect(include_private), separators=(",", ":")).replace("</", "<\\/")
    for name, body in (("engine", engine), ("app", app), ("three", three), ("scene", scene)):
        if "</script" in body:
            raise SystemExit(f"{name} contains </script")
    html = html.replace("%%NOTES%%", notes).replace("%%EXAMPLES%%", examples)
    html = html.replace("%%ENGINE%%", engine).replace("%%ENGINE_MAIN%%", engine)
    html = html.replace("%%KMC%%", kmc).replace("%%MICRO%%", micro)
    html = html.replace("%%THREE%%", three.replace("%%", "%\\u0025")).replace("%%SCENE%%", scene).replace("%%APP%%", app)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(html)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--include-private", action="store_true")
    ap.add_argument("-o", "--output", default=str(ROOT / "studio" / "dist" / "SiC_Growth_Studio.html"))
    a = ap.parse_args()
    out = build(a.include_private, Path(a.output))
    print(f"wrote {out} ({out.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
