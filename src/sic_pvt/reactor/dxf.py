"""Minimal, dependency-free reader for ASCII DXF half-sections of axisymmetric furnaces.

Reads LINE, LWPOLYLINE (with bulges), POLYLINE/VERTEX, ARC and CIRCLE entities from the ENTITIES
section (blocks referenced by INSERT are expanded without rotation/scale beyond uniform scale).
Everything is returned as straight segments in millimetres; arcs are split so that the chord error
stays below ``arc_tol_mm``.

Coordinates: DXF x → radius r, DXF y → height z. The symmetry axis is at x = ``axis_x`` (default 0);
geometry left of the axis is dropped.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from pathlib import Path

# $INSUNITS codes → millimetres
_UNIT_MM = {0: 1.0, 1: 25.4, 2: 304.8, 4: 1.0, 5: 10.0, 6: 1000.0, 8: 2.54e-5, 9: 0.0254, 10: 914.4, 14: 100.0}


@dataclass
class DxfGeometry:
    segments: list[tuple[float, float, float, float]]   # (r0, z0, r1, z1) in mm
    layers: list[str]                                    # layer per segment
    closed_loops: list[list[tuple[float, float]]] = field(default_factory=list)  # closed polylines/circles
    loop_layers: list[str] = field(default_factory=list)
    units_mm: float = 1.0
    warnings: list[str] = field(default_factory=list)

    @property
    def bbox(self) -> tuple[float, float, float, float]:
        rs = [v for s in self.segments for v in (s[0], s[2])]
        zs = [v for s in self.segments for v in (s[1], s[3])]
        return min(rs), min(zs), max(rs), max(zs)

    def to_json(self) -> dict:
        return {"segments": [list(map(lambda v: round(v, 6), s)) for s in self.segments], "layers": self.layers,
                "warnings": self.warnings}


def _pairs(text: str):
    lines = text.splitlines()
    for i in range(0, len(lines) - 1, 2):
        code = lines[i].strip()
        try:
            yield int(code), lines[i + 1].strip()
        except ValueError:
            continue


def _bulge_points(p0, p1, bulge, tol):
    """Points (excluding p0, including p1) approximating an arc segment with DXF bulge."""
    if abs(bulge) < 1e-12:
        return [p1]
    (x0, y0), (x1, y1) = p0, p1
    chord = math.hypot(x1 - x0, y1 - y0)
    if chord == 0:
        return [p1]
    theta = 4.0 * math.atan(bulge)                   # included angle (signed)
    radius = chord / (2.0 * math.sin(abs(theta) / 2.0))
    # centre
    mx, my = (x0 + x1) / 2, (y0 + y1) / 2
    d = math.sqrt(max(radius * radius - (chord / 2) ** 2, 0.0))
    nx, ny = -(y1 - y0) / chord, (x1 - x0) / chord
    sgn = 1.0 if (bulge > 0) == (abs(theta) < math.pi) else -1.0
    cx, cy = mx + sgn * d * nx, my + sgn * d * ny
    a0 = math.atan2(y0 - cy, x0 - cx)
    n = max(2, int(math.ceil(abs(theta) / (2 * math.acos(max(-1.0, 1 - tol / max(radius, 1e-9)))))))
    return [(cx + radius * math.cos(a0 + theta * k / n), cy + radius * math.sin(a0 + theta * k / n)) for k in range(1, n)] + [p1]


def _arc_points(cx, cy, r, a0_deg, a1_deg, tol):
    a0, a1 = math.radians(a0_deg), math.radians(a1_deg)
    while a1 <= a0:
        a1 += 2 * math.pi
    sweep = a1 - a0
    n = max(2, int(math.ceil(sweep / (2 * math.acos(max(-1.0, 1 - tol / max(r, 1e-9)))))))
    return [(cx + r * math.cos(a0 + sweep * k / n), cy + r * math.sin(a0 + sweep * k / n)) for k in range(n + 1)]


def _parse_entities(pairs, arc_tol):
    """Yield ('poly', layer, points, closed) records from a list of (code, value) pairs."""
    ents = []
    i = 0
    n = len(pairs)
    while i < n:
        code, val = pairs[i]
        if code != 0:
            i += 1
            continue
        etype = val
        j = i + 1
        rec = []
        while j < n and pairs[j][0] != 0:
            rec.append(pairs[j])
            j += 1
        layer = next((v for c, v in rec if c == 8), "0")
        if etype == "LINE":
            g = dict(rec)
            pts = [(float(g.get(10, 0)), float(g.get(20, 0))), (float(g.get(11, 0)), float(g.get(21, 0)))]
            ents.append(("poly", layer, pts, False))
        elif etype == "LWPOLYLINE":
            flags = int(next((v for c, v in rec if c == 70), 0))
            verts, bulges = [], []
            cur = None
            for c, v in rec:
                if c == 10:
                    cur = [float(v), 0.0]
                    verts.append(cur)
                    bulges.append(0.0)
                elif c == 20 and cur is not None:
                    cur[1] = float(v)
                elif c == 42 and bulges:
                    bulges[-1] = float(v)
            closed = bool(flags & 1)
            ents.append(("poly", layer, _expand_bulges([tuple(p) for p in verts], bulges, closed, arc_tol), closed))
        elif etype == "POLYLINE":
            flags = int(next((v for c, v in rec if c == 70), 0))
            verts, bulges = [], []
            k = j
            while k < n:
                c, v = pairs[k]
                if c == 0 and v == "VERTEX":
                    m = k + 1
                    vr = []
                    while m < n and pairs[m][0] != 0:
                        vr.append(pairs[m])
                        m += 1
                    gv = dict(vr)
                    verts.append((float(gv.get(10, 0)), float(gv.get(20, 0))))
                    bulges.append(float(gv.get(42, 0)))
                    k = m
                elif c == 0 and v == "SEQEND":
                    k += 1
                    while k < n and pairs[k][0] != 0:
                        k += 1
                    break
                else:
                    k += 1
            closed = bool(flags & 1)
            ents.append(("poly", layer, _expand_bulges(verts, bulges, closed, arc_tol), closed))
            j = k
        elif etype == "ARC":
            g = dict(rec)
            ents.append(("poly", layer, _arc_points(float(g.get(10, 0)), float(g.get(20, 0)), float(g.get(40, 0)),
                                                    float(g.get(50, 0)), float(g.get(51, 360)), arc_tol), False))
        elif etype == "CIRCLE":
            g = dict(rec)
            pts = _arc_points(float(g.get(10, 0)), float(g.get(20, 0)), float(g.get(40, 0)), 0.0, 360.0, arc_tol)
            ents.append(("poly", layer, pts[:-1], True))
        elif etype == "INSERT":
            g = dict(rec)
            ents.append(("insert", layer, (g.get(2, ""), float(g.get(10, 0)), float(g.get(20, 0)),
                                           float(g.get(41, 1)), float(g.get(42, 1)), float(g.get(50, 0))), False))
        i = j
    return ents


def _expand_bulges(verts, bulges, closed, tol):
    if not verts:
        return []
    out = [verts[0]]
    m = len(verts)
    last = m if closed else m - 1
    for k in range(last):
        p0, p1 = verts[k], verts[(k + 1) % m]
        out.extend(_bulge_points(p0, p1, bulges[k], tol))
    if closed and len(out) > 1 and out[-1] == out[0]:
        out.pop()
    return out


def read_dxf(source: str | Path, *, axis_x: float = 0.0, arc_tol_mm: float = 0.05, scale: float | None = None) -> DxfGeometry:
    """Read a DXF file (path) or DXF text and return straight segments in mm (r = x − axis_x, z = y)."""
    if isinstance(source, Path) or (isinstance(source, str) and "\n" not in source and Path(source).exists()):
        text = Path(source).read_text(errors="ignore")
    else:
        text = str(source)
    pairs = list(_pairs(text))
    warnings: list[str] = []

    units = 4
    for k, (c, v) in enumerate(pairs):
        if c == 9 and v == "$INSUNITS" and k + 1 < len(pairs):
            try:
                units = int(pairs[k + 1][1])
            except ValueError:
                pass
            break
    mm = scale if scale is not None else _UNIT_MM.get(units, 1.0)
    if units not in _UNIT_MM and scale is None:
        warnings.append(f"unknown $INSUNITS={units}; assuming millimetres")

    # split into sections
    sections: dict[str, list] = {}
    blocks: dict[str, list] = {}
    k = 0
    while k < len(pairs):
        c, v = pairs[k]
        if c == 0 and v == "SECTION" and k + 1 < len(pairs):
            name = pairs[k + 1][1]
            m = k + 2
            body = []
            while m < len(pairs) and not (pairs[m][0] == 0 and pairs[m][1] == "ENDSEC"):
                body.append(pairs[m])
                m += 1
            sections[name] = body
            k = m
        k += 1
    if "BLOCKS" in sections:
        body = sections["BLOCKS"]
        m = 0
        while m < len(body):
            if body[m] == (0, "BLOCK"):
                name = next((v for c, v in body[m + 1:m + 20] if c == 2), "")
                q = m + 1
                while q < len(body) and body[q][0] != 0:
                    q += 1
                start = q
                while q < len(body) and body[q] != (0, "ENDBLK"):
                    q += 1
                blocks[name] = body[start:q]
                m = q
            m += 1

    def flatten(pairs_, ox=0.0, oy=0.0, sx=1.0, sy=1.0, depth=0):
        out = []
        for kind, layer, data, closed in _parse_entities(pairs_, arc_tol_mm / max(mm, 1e-12)):
            if kind == "poly":
                out.append((layer, [(ox + sx * x, oy + sy * y) for x, y in data], closed))
            elif kind == "insert" and depth < 4:
                name, ix, iy, isx, isy, rot = data
                if abs(rot) > 1e-9:
                    warnings.append(f"INSERT '{name}' is rotated; rotation ignored")
                if name in blocks:
                    out.extend(flatten(blocks[name], ox + sx * ix, oy + sy * iy, sx * isx, sy * isy, depth + 1))
        return out

    polys = flatten(sections.get("ENTITIES", []))
    segs, lays, loops, loop_layers = [], [], [], []
    for layer, pts, closed in polys:
        P = [((x * mm) - axis_x, y * mm) for x, y in pts]
        if closed and len(P) >= 3:
            loops.append(P)
            loop_layers.append(layer)
        seq = P + [P[0]] if closed else P
        for a, b in zip(seq[:-1], seq[1:]):
            if math.hypot(b[0] - a[0], b[1] - a[1]) < 1e-9:
                continue
            clipped = _clip_left(a, b)
            if clipped:
                segs.append(clipped)
                lays.append(layer)
    if not segs:
        raise ValueError("no usable geometry found in the DXF (need LINE/LWPOLYLINE/POLYLINE/ARC/CIRCLE right of the axis)")
    return DxfGeometry(segs, lays, loops, loop_layers, mm, warnings)


def _clip_left(a, b, eps=1e-9):
    """Clip a segment to r >= 0."""
    (x0, y0), (x1, y1) = a, b
    if x0 < -eps and x1 < -eps:
        return None
    if x0 < -eps or x1 < -eps:
        t = (0 - x0) / (x1 - x0)
        xm, ym = 0.0, y0 + t * (y1 - y0)
        if x0 < -eps:
            x0, y0 = xm, ym
        else:
            x1, y1 = xm, ym
    return (max(0.0, x0), y0, max(0.0, x1), y1)


def write_dxf(segments, path: str | Path, layers=None) -> None:
    """Write segments (r0, z0, r1, z1) in mm as LINE entities (R12 ASCII DXF, $INSUNITS = mm)."""
    out = ["0", "SECTION", "2", "HEADER", "9", "$INSUNITS", "70", "4", "0", "ENDSEC", "0", "SECTION", "2", "ENTITIES"]
    for k, (r0, z0, r1, z1) in enumerate(segments):
        lay = layers[k] if layers else "0"
        out += ["0", "LINE", "8", lay, "10", f"{r0:.6f}", "20", f"{z0:.6f}", "30", "0.0",
                "11", f"{r1:.6f}", "21", f"{z1:.6f}", "31", "0.0"]
    out += ["0", "ENDSEC", "0", "EOF"]
    Path(path).write_text("\n".join(out) + "\n")
