"""Command line: ``sic-pvt <command>``.

    sic-pvt import my_furnace.dxf -o furnaces/mine/furnace.json   # regions + guessed materials (edit, or use the studio)
    sic-pvt check furnaces/mine/furnace.json --png preview.png      # problems, region table, picture
    sic-pvt steady furnaces/mine/furnace.json --T 2050 --P 267       # steady state at a pyrometer setpoint
    sic-pvt run furnaces/mine/furnace.json -o outputs/run1           # full recipe → result.json, series.csv
    sic-pvt studio                                                   # browser front end on the Python engine
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path


def _table(rows, cols):
    w = {c: max(len(c), *(len(str(r.get(c, ""))) for r in rows)) for c in cols}
    print("  ".join(c.ljust(w[c]) for c in cols))
    for r in rows:
        print("  ".join(str(r.get(c, "")).ljust(w[c]) for c in cols))


def cmd_import(a):
    from .reactor import api
    from .reactor.spec import save_spec
    text = Path(a.dxf).read_text(errors="ignore")
    res = api.import_dxf(text, a.name or Path(a.dxf).stem, a.axis)
    spec = res["spec"]
    out = Path(a.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    spec["geometry"] = {"dxf": out.parent.joinpath(Path(a.dxf).name).name, "axis_x_mm": a.axis, "tol_mm": 0.05, "drop_frame": True}
    if Path(a.dxf).resolve() != out.parent.joinpath(Path(a.dxf).name).resolve():
        shutil.copy(a.dxf, out.parent / Path(a.dxf).name)
    save_spec(spec, out)
    for w in res["warnings"]:
        print("warning:", w)
    rows = [{"id": g["id"], "point": g["point"], "area_mm2": next(r["area_mm2"] for r in res["regions"] if r["id"] == g["id"]),
             "material": g["material"] + (" (guess)" if g.get("guess") else ""), "note": g.get("label", "")} for g in res["guesses"]]
    _table(rows, ["id", "point", "area_mm2", "material", "note"])
    print(f"\nwrote {out}. Set each region's material/role (seed, source) in the file or in the studio, then: sic-pvt check {out}")


def cmd_check(a):
    from .reactor import api, load_spec
    spec = load_spec(a.spec)
    res = api.check(spec)
    _table(res["regions"], ["id", "point", "area_mm2", "material", "role"])
    print(f"\nseed diameter: {res['seed_diameter_mm']:.1f} mm")
    for p in res["problems"]:
        print("problem:", p)
    if a.png:
        preview_png(spec, a.png)
        print("wrote", a.png)
    return 1 if res["problems"] else 0


def preview_png(spec, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.colors import ListedColormap
    from .reactor import MATERIALS, resolve
    cg = resolve(spec)
    keys = list(MATERIALS)
    code = np.vectorize(keys.index)(cg.material)
    fig, ax = plt.subplots(figsize=(6, 9))
    ax.pcolormesh(cg.grid.rf, cg.grid.zf, code, cmap=ListedColormap([MATERIALS[k].color for k in keys]), vmin=-0.5, vmax=len(keys) - 0.5)
    for r in cg.grid.info:
        if not r["exterior"]:
            ax.text(*r["point"], str(r["id"]), fontsize=7, ha="center", va="center")
    ax.set_aspect("equal")
    ax.set_xlabel("r (mm)")
    ax.set_ylabel("z (mm)")
    ax.set_title(spec.get("name", ""))
    fig.savefig(path, dpi=110, bbox_inches="tight")


def cmd_steady(a):
    from .reactor import Furnace, load_spec
    from .reactor.transport import solve_transport
    F = Furnace(load_spec(a.spec))
    F.steady(a.T, a.P)
    print(f"load power {F.P / 1e3:.2f} kW (generator {F.P / F.eff / 1e3:.2f} kW)")
    for k in F.case.pyro:
        print(f"pyrometer {k}: {F.pyrometer(k) - 273.15:.1f} °C")
    tr = solve_transport(F)
    if tr and tr.front["faces"]:
        f0, f1 = tr.front["faces"][0], tr.front["faces"][-1]
        print(f"seed centre {f0['T_K'] - 273.15:.1f} °C, σ_v {f0['sigma_v']:.4f}, rate {f0['rate_mm_h']:.3f} mm/h")
        print(f"seed edge   {f1['T_K'] - 273.15:.1f} °C, σ_v {f1['sigma_v']:.4f}, rate {f1['rate_mm_h']:.3f} mm/h")


def cmd_run(a):
    from .reactor import run_case, save_result, load_spec
    spec = load_spec(a.spec)
    recipe = json.loads(Path(a.recipe).read_text()) if a.recipe else None

    def prog(f, row):
        sys.stdout.write(f"\r{100 * f:5.1f}%  t={row['t_h']:6.2f} h  {row.get('stage', ''):10s}")
        sys.stdout.flush()
    res = run_case(spec, recipe, hours=a.hours, progress=prog)
    print()
    out = save_result(res, a.output)
    print(json.dumps(res["summary"], indent=1, default=float))
    print("wrote", out)


def cmd_studio(a):
    from .reactor.server import serve
    serve(a.port, not a.no_browser)


def main(argv=None):
    p = argparse.ArgumentParser(prog="sic-pvt", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("import", help="DXF → furnace.json with guessed materials")
    s.add_argument("dxf"); s.add_argument("-o", "--output", required=True); s.add_argument("--name"); s.add_argument("--axis", type=float, default=0.0)
    s.set_defaults(fn=cmd_import)
    s = sub.add_parser("check", help="validate a furnace spec")
    s.add_argument("spec"); s.add_argument("--png")
    s.set_defaults(fn=cmd_check)
    s = sub.add_parser("steady", help="steady state at a pyrometer setpoint")
    s.add_argument("spec"); s.add_argument("--T", type=float, default=2050.0); s.add_argument("--P", type=float, default=267.0)
    s.set_defaults(fn=cmd_steady)
    s = sub.add_parser("run", help="run a recipe")
    s.add_argument("spec"); s.add_argument("-o", "--output", default="outputs/run"); s.add_argument("--recipe"); s.add_argument("--hours", type=float)
    s.set_defaults(fn=cmd_run)
    s = sub.add_parser("studio", help="open the studio on the Python engine")
    s.add_argument("--port", type=int, default=8765); s.add_argument("--no-browser", action="store_true")
    s.set_defaults(fn=cmd_studio)
    a = p.parse_args(argv)
    return a.fn(a) or 0


if __name__ == "__main__":
    raise SystemExit(main())
