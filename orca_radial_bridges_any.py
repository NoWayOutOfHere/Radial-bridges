# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy>=1.26,<3", "shapely>=2.0,<3"]
#
# [tool.orcaslicer.plugin]
# name = "Radial Bridges"
# version = "0.5.3"
# description = "Shortens eligible bridges over ring grooves, arcs, ovals and rectangular rings while preserving Orca's counterbore support."
# ///
"""Radial Bridges for OrcaSlicer 2.5 (slicing-pipeline plugin; also runs as a post-processing script).

Orca bridges every area with straight parallel lines. Over round gaps (ring grooves, counterbores, round
lids) those lines run along the gap instead of across it. This plugin rebuilds each bridge area from the
G-code and refills it in tidy groups:

1. Find the centre of the round shape (the hole it surrounds, or a circle fit for ring pieces).
2. Narrow bands (grooves, arcs, ovals): walk around the band laying groups of parallel lines straight across
   it, printed as one snake. When the band has turned too far, the direction turns over a few touching
   lines and the next group starts. Narrow closed grooves can use a smoothed outline for even turns.
3. Small supported rings and bands wider than a quarter of their radius: an even wheel of radial
   lines, the shortest crossing everywhere; the flow of each piece follows the spacing to its neighbours.
4. Keep Orca's lines when the bridge is not round, the new lines are longer than the allowed span and do
   not at least halve Orca's longest span, Orca's lines are already as short, or the new fill would leave
   gaps. Material per bridge stays the same. Output uses the tag style of the file (Bambu or others).
5. Evaluate each bridge island and each layer separately. Apply the radial pattern to supported bridge
   layers that follow a reworked bridge, also when the outline changes between layers.
6. Preserve bridge areas next to floating wall loops and the toolpaths Orca uses to support counterbores.

Licence: GPL-3.0-or-later.

Command line (post-processing script): python orca_radial_bridges_any.py <file.gcode> [settings.json]
(with a Python that has numpy and shapely, e.g. Orca's own python with its plugin packages on PYTHONPATH)
"""
import json
from itertools import groupby
import math
import os
import re
import sys

import numpy as np  # Orca installs numpy and shapely for the plugin (see the dependencies above)
import shapely
from shapely.geometry import LineString, MultiPolygon, Point, Polygon
from shapely.geometry.polygon import orient
from shapely.ops import substring

try:  # inside OrcaSlicer 2.5
    import orca  # type: ignore
except ImportError:  # command line / tests
    orca = None

VERSION = "0.5.3"
MARK = "; Radial Bridges v"
DEFAULTS = {
    "enabled": True,
    "max_span_mm": 30.0,          # longest unsupported line, unless the new lines at least halve Orca's span
    "spacing_percent": 100.0,     # line pitch relative to Orca's bridge pitch
    "group_angle_deg": 12.0,      # a new group of parallel lines starts every this many degrees
    "include_internal": False,    # also rework "Internal Bridge" (over sparse infill)
    "min_area_mm2": 2.0,
    "min_coverage_percent": 97.0,
}

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)"
WORD = re.compile(r"([A-Z])(" + NUM + r")")
FEATURE_TAGS = ("; FEATURE:", ";TYPE:")
LAYER_TAGS = ("; CHANGE_LAYER", ";LAYER_CHANGE")
HEIGHT_TAGS = ("; LAYER_HEIGHT:", ";HEIGHT:")
OBJECT_START = "; printing object "
OBJECT_END = "; stop printing object "
BRIDGE = {"Bridge", "Bridge infill", "Overhang area"}
INTERNAL_BRIDGE = {"Internal Bridge", "Internal bridge infill"}
EXTRA_BRIDGE_ROLES = {
    "external_bridge_only": BRIDGE,
    "internal_bridge_only": INTERNAL_BRIDGE,
    "apply_to_all": BRIDGE | INTERNAL_BRIDGE,
}
COUNTERBORE_SUPPORT = {"partiallybridge", "sacrificiallayer"}
STATS = {}  # diagnostics of the last spokes() call
MAX_GRAZE = math.sin(math.radians(40))  # far end may deviate this much from square
# Bands wider than this share of their middle radius get a radial wheel instead of groups: groups may only
# turn about a third of a line per line (no gaps), which cannot keep up with a wide, tightly curved band.
WIDE_BAND = 0.25
WALLS = {"Outer wall", "Inner wall", "Overhang wall", "External perimeter", "Perimeter", "Overhang perimeter"}
BRIDGE_CONTROLS = {"M73", "M106", "M107", "M204", "M205", "M572", "M593", "M900",
                   "SET_FAN_SPEED", "SET_PRESSURE_ADVANCE", "SET_VELOCITY_LIMIT"}


# ---------------------------------------------------------------- settings

def settings(values=None):
    s = dict(DEFAULTS)
    for k, v in (values or {}).items():
        if k in DEFAULTS:
            s[k] = v
    for k in ("max_span_mm", "spacing_percent", "group_angle_deg", "min_area_mm2", "min_coverage_percent"):
        v = s[k]
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) or v <= 0:
            raise ValueError(f"{k} must be a positive number")
    if not 50 <= s["spacing_percent"] <= 200:
        raise ValueError("spacing_percent must be between 50 and 200")
    if not 2 <= s["group_angle_deg"] <= 45:
        raise ValueError("group_angle_deg must be between 2 and 45")
    s["enabled"] = bool(s["enabled"])
    s["include_internal"] = bool(s["include_internal"])
    return s


def read_config(lines):
    """Orca writes every setting as '; key = value' (BBL at the top, others at the end)."""
    cfg = {}
    for line in lines:
        if line.startswith("; ") and " = " in line:
            k, _, v = line[2:].partition(" = ")
            k = k.strip()
            if re.fullmatch(r"[a-z0-9_]+", k):
                cfg[k] = v.strip()
    return cfg


def first_number(text, default):
    if text is None:
        return default
    for part in re.split(r"[,;\s\"]+", text):
        try:
            v = float(part)
            if math.isfinite(v):
                return v
        except ValueError:
            continue
    return default


# ---------------------------------------------------------------- parsing

class Move:
    __slots__ = ("idx", "x0", "y0", "x1", "y1", "z", "e", "f", "pts", "width", "height",
                 "tool", "e_before", "rel_e", "abs_xy")

    def __init__(self, idx, x0, y0, x1, y1, z, e, f, pts, width, height, tool, e_before, rel_e, abs_xy):
        self.idx, self.x0, self.y0, self.x1, self.y1, self.z, self.e, self.f, self.pts = \
            idx, x0, y0, x1, y1, z, e, f, pts
        self.width, self.e_before, self.rel_e, self.abs_xy = width, e_before, rel_e, abs_xy
        self.height, self.tool = height, tool


class Block:
    """One bridge feature: lines first..last (last = final extrusion line)."""

    def __init__(self, layer, feature, first, width, object_name):
        self.layer, self.feature, self.first, self.width = layer, feature, first, width
        self.object_name = object_name
        self.moves = []
        self.bbl_tags = True     # "; FEATURE: x" / "; LINE_WIDTH: w" (Bambu) or ";TYPE:x" / ";WIDTH:w" (others)

    @property
    def last(self):
        return self.moves[-1].idx


def arc_points(x0, y0, x1, y1, i, j, cw):
    cx, cy = x0 + i, y0 + j
    a0 = math.atan2(y0 - cy, x0 - cx)
    a1 = math.atan2(y1 - cy, x1 - cx)
    r = math.hypot(x0 - cx, y0 - cy)
    if cw:
        while a1 >= a0:
            a1 -= 2 * math.pi
    else:
        while a1 <= a0:
            a1 += 2 * math.pi
    n = max(2, int(abs(a1 - a0) * r / 0.3) + 1)
    return [(cx + r * math.cos(a0 + (a1 - a0) * k / n), cy + r * math.sin(a0 + (a1 - a0) * k / n))
            for k in range(1, n + 1)]


def parse(lines, include_internal):
    """Return (layers, blocks). layers[k] = list of (feature, width, points array) extrusion paths."""
    wanted = BRIDGE | (INTERNAL_BRIDGE if include_internal else set())
    x = y = z = 0.0
    e_abs = 0.0
    rel_e = True
    abs_xy = True
    f = 1800.0
    feature, width = "", 0.4
    height, tool = None, None
    object_name = None
    layer = 0
    layers = [[]]
    blocks = []
    block = None
    path, path_meta = None, None

    def flush_path():
        nonlocal path
        if path is not None and len(path) >= 2:
            layers[layer].append((path_meta[0], path_meta[1], np.array(path)))
        path = None

    def close_block():
        nonlocal block
        if block is not None:
            if block.moves:
                blocks.append(block)
            block = None

    for idx, raw in enumerate(lines):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(";"):
            if line.startswith(LAYER_TAGS):
                flush_path()
                close_block()
                layer += 1
                layers.append([])
            elif line.startswith(FEATURE_TAGS):
                flush_path()
                close_block()
                feature = line.split(":", 1)[1].strip()
                if feature in wanted:
                    block = Block(layer, feature, idx, width, object_name)
                    block.bbl_tags = line.startswith("; FEATURE:")
            elif line.startswith(("; LINE_WIDTH:", ";WIDTH:")):
                width = first_number(line.split(":", 1)[1], width)
                if block is not None and not block.moves:
                    block.width = width
            elif line.startswith(HEIGHT_TAGS):
                height = first_number(line.split(":", 1)[1], height)
            elif line.startswith((OBJECT_START, OBJECT_END)):
                flush_path()
                close_block()
                object_name = line[len(OBJECT_START):] if line.startswith(OBJECT_START) else None
            continue
        code = line.split(";", 1)[0].strip()
        if not code:
            continue
        head = code.split(None, 1)[0].upper()
        tool_change = head.startswith("T") and head[1:].isdigit()
        if block is not None and (tool_change or head.startswith(("M624", "M625", "EXCLUDE_OBJECT"))):
            flush_path()
            close_block()
        if tool_change:
            tool = int(head[1:])
        elif head in ("M82",):
            rel_e = False
        elif head in ("M83",):
            rel_e = True
        elif head == "G90":
            abs_xy = True
        elif head == "G91":
            abs_xy = False
        elif head == "G92":
            w = dict(WORD.findall(code[3:].upper()))
            x, y, z, e_abs = (float(w.get(axis, current)) for axis, current in zip("XYZE", (x, y, z, e_abs)))
            flush_path()
        if head not in ("G0", "G1", "G2", "G3"):
            continue
        w = dict(WORD.findall(code[len(head):].upper()))
        nx, ny, nz = x, y, z
        if "X" in w:
            nx = float(w["X"]) if abs_xy else x + float(w["X"])
        if "Y" in w:
            ny = float(w["Y"]) if abs_xy else y + float(w["Y"])
        if "Z" in w:
            nz = float(w["Z"]) if abs_xy else z + float(w["Z"])
        if "F" in w:
            f = float(w["F"])
        e_before, de = e_abs, 0.0
        if "E" in w:
            ev = float(w["E"])
            de = ev if rel_e else ev - e_abs
            e_abs = e_abs + ev if rel_e else ev
        moved = (nx != x or ny != y)
        if de > 0 and moved:
            if head in ("G2", "G3"):
                pts = arc_points(x, y, nx, ny, float(w.get("I", 0)), float(w.get("J", 0)), head == "G2")
            else:
                pts = [(nx, ny)]
            if path is None or path_meta != (feature, width):
                flush_path()
                path, path_meta = [(x, y)], (feature, width)
            path.extend(pts)
            if block is not None:
                block.moves.append(Move(idx, x, y, nx, ny, nz, de, f, [(x, y)] + pts,
                                        width, height, tool, e_before, rel_e, abs_xy))
        else:
            flush_path()
        x, y, z = nx, ny, nz
    flush_path()
    close_block()
    return layers, blocks, rel_e


# ---------------------------------------------------------------- geometry helpers

def footprint(paths, scale=1.0):
    geoms = []
    for _feature, w, pts in paths:
        if len(pts) >= 2:
            geoms.append(shapely.buffer(LineString(pts), max(w, 0.1) * 0.5 * scale, quad_segs=3))
    if not geoms:
        return Polygon()
    return shapely.union_all(geoms)


def polygons(geom):
    if geom is None or geom.is_empty:
        return []
    if isinstance(geom, Polygon):
        return [geom]
    if isinstance(geom, MultiPolygon):
        return list(geom.geoms)
    return [g for g in getattr(geom, "geoms", []) if isinstance(g, Polygon) and not g.is_empty]


def safe_difference(a, b):
    """a - b, retried on a 1 µm grid when GEOS reports a topology problem."""
    try:
        return a.difference(b)
    except shapely.errors.GEOSException:
        return shapely.difference(shapely.make_valid(a), shapely.make_valid(b), grid_size=1e-3)


def opening(geom, r):
    return geom.buffer(-r, quad_segs=4).buffer(r, quad_segs=4)


def pitch_of(moves, fallback):
    """Median distance between neighbouring parallel straight bridge lines."""
    segs = []
    for m in moves:
        L = math.hypot(m.x1 - m.x0, m.y1 - m.y0)
        if L > 2.0 and len(m.pts) == 2:
            segs.append(((m.x0 + m.x1) / 2, (m.y0 + m.y1) / 2, (m.x1 - m.x0) / L, (m.y1 - m.y0) / L, L))
    if len(segs) < 3:
        return fallback
    arr = np.array(segs)
    dists = []
    for i in range(len(arr)):
        mx, my, ux, uy, _ = arr[i]
        dx, dy = arr[:, 0] - mx, arr[:, 1] - my
        par = np.abs(arr[:, 2] * ux + arr[:, 3] * uy) > 0.995
        along = np.abs(dx * ux + dy * uy)
        perp = np.abs(-dx * uy + dy * ux)
        ok = par & (perp > 0.05) & (along < arr[:, 4] / 2 + arr[i, 4] / 2)
        if ok.any():
            dists.append(perp[ok].min())
    if len(dists) < 3:
        return fallback
    p = float(np.median(dists))
    return p if 0.5 * fallback <= p <= 2.0 * fallback else fallback


def runs_outside(lines_, support, step=0.2):
    """Longest continuous length of each line that is not over support (sampled every step mm)."""
    out = []
    empty = support.is_empty
    if not empty:
        shapely.prepare(support)
    for ln in lines_:
        L = ln.length
        if empty or L == 0:
            out.append(L)
            continue
        n = max(2, int(math.ceil(L / step)) + 1)
        c = np.asarray(ln.coords)
        if len(c) == 2:
            xy = c[0] + np.linspace(0, 1, n)[:, None] * (c[1] - c[0])
        else:
            xy = np.array([ln.interpolate(t, normalized=True).coords[0] for t in np.linspace(0, 1, n)])
        free = ~shapely.contains_xy(support, xy[:, 0], xy[:, 1])
        best = run = 0
        for f in free:
            run = run + 1 if f else 0
            best = max(best, run)
        out.append(best * L / (n - 1))
    return out


def coverage(region, paths, s):
    """Sample the region every s/2. Returns (percent within reach of a line, largest distance to a line)."""
    if not paths:
        return 0.0, float("inf")
    x0, y0, x1, y1 = region.bounds
    step = s / 2
    xs, ys = np.meshgrid(np.arange(x0 + step / 2, x1, step), np.arange(y0 + step / 2, y1, step))
    xs, ys = xs.ravel(), ys.ravel()
    shapely.prepare(region)
    inside = shapely.contains_xy(region, xs, ys)
    xs, ys = xs[inside], ys[inside]
    if len(xs) == 0:
        return 100.0, 0.0
    segs = shapely.linestrings([[a, b] for a, b, _w in paths])
    half = np.array([w * s / 2 for _a, _b, w in paths])
    tree = shapely.STRtree(segs)
    pts = shapely.points(xs, ys)
    (_pi, si), dist = tree.query_nearest(pts, return_distance=True, all_matches=False)
    ok = dist <= half[si] + 0.15 * s
    # the outline lies half a line outside Orca's own line ends, so holes are judged away from it
    inner = shapely.distance(region.boundary, pts) > 0.5 * s
    return 100.0 * float(ok.mean()), float(dist[inner].max()) if inner.any() else 0.0


class Grid:
    """Bucket index for accepted line strings."""

    def __init__(self, cell=2.0):
        self.cell, self.buckets, self.items = cell, {}, []

    def _cells(self, geom, pad):
        x0, y0, x1, y1 = geom.bounds
        c = self.cell
        for i in range(int(math.floor((x0 - pad) / c)), int(math.floor((x1 + pad) / c)) + 1):
            for j in range(int(math.floor((y0 - pad) / c)), int(math.floor((y1 + pad) / c)) + 1):
                yield (i, j)

    def add(self, geom):
        k = len(self.items)
        self.items.append(geom)
        for key in self._cells(geom, 0.0):
            self.buckets.setdefault(key, []).append(k)
        return k

    def near(self, geom, pad):
        seen = set()
        for key in self._cells(geom, pad):
            for k in self.buckets.get(key, ()):
                if k not in seen:
                    seen.add(k)
                    yield k


# ---------------------------------------------------------------- fill generation

def segments_of(geom):
    """All outline segments of a (multi)polygon as an (n, 4) array x0 y0 x1 y1."""
    segs = []
    for poly in polygons(geom):
        for ring in [poly.exterior, *poly.interiors]:
            c = np.asarray(ring.coords)
            if len(c) >= 2:
                segs.append(np.hstack([c[:-1], c[1:]]))
    return np.vstack(segs) if segs else np.zeros((0, 4))


class Caster:
    """Ray casting against a polygon outline (STRtree of its segments)."""

    def __init__(self, geom):
        self.segs = segments_of(geom)
        self.tree = shapely.STRtree(shapely.linestrings(self.segs.reshape(-1, 2, 2)))

    def cast(self, origins, dirs, reach):
        origins, dirs = np.asarray(origins, float).reshape(-1, 2), np.asarray(dirs, float).reshape(-1, 2)
        t_out = np.full(len(origins), np.inf)
        rays = shapely.linestrings(np.stack([origins, origins + dirs * reach], axis=1))
        ri, si = self.tree.query(rays)
        if len(ri) == 0:
            return t_out
        a = self.segs[si, 0:2]
        d = self.segs[si, 2:4] - a
        o, u = origins[ri], dirs[ri]
        denom = u[:, 0] * d[:, 1] - u[:, 1] * d[:, 0]
        w = a - o
        with np.errstate(divide="ignore", invalid="ignore"):
            t = (w[:, 0] * d[:, 1] - w[:, 1] * d[:, 0]) / denom
            v = (w[:, 0] * u[:, 1] - w[:, 1] * u[:, 0]) / denom
        ok = (np.abs(denom) > 1e-12) & (t > 1e-7) & (t <= reach) & (v >= -1e-9) & (v <= 1 + 1e-9)
        np.minimum.at(t_out, ri[ok], t[ok])
        return t_out

    def crossing(self, p, reach, k=36):
        """Direction (unit) and length of the shortest chord through point p."""
        ang = np.linspace(0, math.pi, k, endpoint=False)
        u = np.stack([np.cos(ang), np.sin(ang)], axis=1)
        P = np.tile(p, (k, 1))
        L = self.cast(P, u, reach) + self.cast(P, -u, reach)
        j = int(np.argmin(L))
        if not np.isfinite(L[j]):
            return None, math.inf
        fine = ang[j] + np.linspace(-math.pi / k, math.pi / k, 9)
        u2 = np.stack([np.cos(fine), np.sin(fine)], axis=1)
        P2 = np.tile(p, (9, 1))
        L2 = self.cast(P2, u2, reach) + self.cast(P2, -u2, reach)
        i = int(np.argmin(L2))
        return u2[i], float(L2[i])


def fit_center(poly):
    """Centre the ring/arc/oval bridge curves around: the hole it surrounds, else a circle fit."""
    if poly.interiors:
        hole = Polygon(max(poly.interiors, key=lambda r: Polygon(r).area))
        c = hole.centroid
        if len(poly.interiors) == 1:
            outer_center = shapely.minimum_bounding_circle(poly).centroid
            outer_radius = shapely.minimum_bounding_radius(poly)
            if hole.contains(outer_center) and c.distance(outer_center) > 0.1 * outer_radius:
                # With an off-center hole, the outer center spaces spokes more evenly at the wider rim.
                c = outer_center
        return c.x, c.y
    pts = np.asarray(poly.exterior.coords)
    x, y = pts[:, 0], pts[:, 1]
    sol = np.linalg.lstsq(np.column_stack([x, y, np.ones_like(x)]), x * x + y * y, rcond=None)[0]
    cx, cy = sol[0] / 2, sol[1] / 2
    r = np.hypot(x - cx, y - cy)
    if r.mean() < 1.5 * (np.percentile(r, 95) - np.percentile(r, 5)):
        # A long open arc has two curved boundaries. Fitting one circle to all their points can bias
        # the center toward the filled band. Its outer arc can still define an enclosing circle.
        center = shapely.minimum_bounding_circle(poly).centroid
        if poly.distance(center) <= 0.1 * shapely.minimum_bounding_radius(poly):
            return None
        return center.x, center.y
    return cx, cy


def march_fill(poly, s, group_deg):
    """Walk around a ring, arc or oval band laying parallel lines across it, one group after another.

    Lines of a group are parallel and one pitch s apart, square to the band where the group starts. When the
    band has turned by more than group_deg/2, a new group starts: its first line touches the previous line at
    their closest point (exactly one pitch), and the narrow wedge on the other side is filled with short
    lines of the new group. Returns ([LineString] in print order, number of groups) or None.
    """
    c = fit_center(poly)
    if c is None:
        return None
    c = np.array(c)
    caster = Caster(poly)
    shapely.prepare(poly)
    outline = poly.boundary
    bpts = np.vstack([np.asarray(r.coords) for r in [poly.exterior, *poly.interiors]])
    radii = np.hypot(bpts[:, 0] - c[0], bpts[:, 1] - c[1])
    R = float(radii.max()) * 2 + 10
    half = math.radians(group_deg) / 2
    closed = Polygon(poly.exterior).contains(Point(c)) and not poly.contains(Point(c))
    bang = np.arctan2(bpts[:, 1] - c[1], bpts[:, 0] - c[0])
    if closed:
        phi0, extent = 0.0, 2 * math.pi
    else:
        a = np.sort(bang)
        gaps = np.diff(np.concatenate([a, a[:1] + 2 * math.pi]))
        g = int(np.argmax(gaps))
        phi0, extent = float(a[(g + 1) % len(a)]), float(2 * math.pi - gaps[g])

    def band_middle(phi):
        ray = LineString([c, c + R * np.array([math.cos(phi), math.sin(phi)])])
        piece = poly.intersection(ray)
        parts = [q for q in getattr(piece, "geoms", [piece]) if q.geom_type == "LineString" and q.length > 0]
        if not parts:
            return None
        q = min(parts, key=lambda x: Point(c).distance(x))
        m = q.interpolate(0.5, normalized=True)
        return np.array([m.x, m.y])

    def local_dir(p):
        """Direction across the band at p (normal of the smoothed centre line) and the walking direction."""
        r = float(np.hypot(*(p - c)))
        phi = math.atan2(p[1] - c[1], p[0] - c[0])
        d = min(0.5, max(1.5 / max(r, 1e-6), 0.002))
        a, b = band_middle(phi - d), band_middle(phi + d)
        if a is not None and b is not None and np.hypot(*(b - a)) > 1e-6:
            tan = (b - a) / np.hypot(*(b - a))
            u = np.array([-tan[1], tan[0]])
        else:
            u, _L = caster.crossing(p, R)
            if u is None:
                return None
        if np.dot(u, p - c) < 0:
            u = -u
        t = np.array([-u[1], u[0]])
        if np.dot(t, np.array([-(p - c)[1], (p - c)[0]])) < 0:   # walk counter-clockwise
            t = -t
        return u, t

    grid, lines = Grid(2.0), []

    def free_parts(q, u, ref):
        """Pieces of the line through q (direction u) next to ref that keep one pitch from placed lines."""
        cut = LineString([q - u * R, q + u * R]).intersection(poly)
        parts = [x for x in getattr(cut, "geoms", [cut]) if x.geom_type == "LineString" and x.length > 0]
        if not parts:
            return []
        part = min(parts, key=lambda x: x.distance(Point(ref)))
        if part.distance(Point(ref)) > 2.0 * s:
            return []
        near = [grid.items[k] for k in grid.near(part, s)]
        if near:
            part = safe_difference(part, shapely.union_all([x.buffer(0.95 * s, quad_segs=3) for x in near]))
        return [x for x in getattr(part, "geoms", [part]) if x.geom_type == "LineString" and x.length >= s]

    def anchored(ln):
        """Both ends rest on material: each end lies at the bridge outline (where Orca's lines end too)."""
        return all(outline.distance(Point(xy)) <= 0.7 * s for xy in (ln.coords[0], ln.coords[-1]))

    def full_line(mid, u):
        """The whole crossing of the band through mid along u, ends pulled back half a line."""
        cut = LineString([mid - u * R, mid + u * R]).intersection(poly)
        parts = [x for x in getattr(cut, "geoms", [cut]) if x.geom_type == "LineString" and x.length >= s]
        if not parts:
            return None
        x = min(parts, key=lambda g: g.distance(Point(mid)))
        (x0, y0), (x1, y1) = x.coords[0], x.coords[-1]
        L = x.length
        fx, fy = (x1 - x0) / L, (y1 - y0) / L
        d = 0.45 * s if L > 2 * s else 0.0
        return LineString([(x0 + fx * d, y0 + fy * d), (x1 - fx * d, y1 - fy * d)])

    def close_seam(lines):
        """Where the ring closes: drop the lines cut short by the first ones, then share the gap between the
        last full line and the first line evenly with whole lines that turn from one direction to the other."""
        while len(lines) > 4 and not anchored(lines[-1]):
            lines.pop()
        a, b = lines[-1], lines[0]
        ma = np.array(a.interpolate(0.5, normalized=True).coords[0])
        mb = np.array(b.interpolate(0.5, normalized=True).coords[0])
        ua = np.subtract(a.coords[-1], a.coords[0]) / a.length
        ub = np.subtract(b.coords[-1], b.coords[0]) / b.length
        if np.dot(ua, ma - c) < 0:
            ua = -ua
        if np.dot(ub, mb - c) < 0:
            ub = -ub
        gap = float(np.hypot(*(mb - ma)))
        k = int(round(gap / s)) - 1
        if k <= 0:
            return
        pa = math.atan2(ma[1] - c[1], ma[0] - c[0])
        pb = math.atan2(mb[1] - c[1], mb[0] - c[0])
        dp = (pb - pa) % (2 * math.pi)
        if dp > math.pi:
            dp -= 2 * math.pi
        da = math.atan2(ua[0] * ub[1] - ua[1] * ub[0], float(np.dot(ua, ub)))
        for i in range(1, k + 1):
            f = i / (k + 1)
            mid = band_middle(pa + dp * f)
            if mid is None:
                mid = ma + (mb - ma) * f
            ang = da * f
            u_i = np.array([ua[0] * math.cos(ang) - ua[1] * math.sin(ang), ua[0] * math.sin(ang) + ua[1] * math.cos(ang)])
            ln = full_line(mid, u_i)
            if ln is not None:
                lines.append(ln)

    def place(free, u):
        free.sort(key=lambda x: float(np.dot(np.asarray(x.coords[0]) - c, u)))
        for x in free:
            (x0, y0), (x1, y1) = x.coords[0], x.coords[-1]
            L = x.length
            fx, fy = (x1 - x0) / L, (y1 - y0) / L
            # ends on the bridge outline: pull back half a line like Orca does; ends at a neighbour stay
            d0 = 0.45 * s if outline.distance(Point(x0, y0)) < 1e-3 and L > 2 * s else 0.0
            d1 = 0.45 * s if outline.distance(Point(x1, y1)) < 1e-3 and L > 2 * s else 0.0
            ln = LineString([(x0 + fx * d0, y0 + fy * d0), (x1 - fx * d1, y1 - fy * d1)])
            grid.add(ln)
            lines.append(ln)

    step = s / max(float(radii.min()), s)
    p, phi = None, phi0 + (step if not closed else 0.0)
    while p is None and phi < phi0 + extent:
        p = band_middle(phi)
        phi += step
    if p is None:
        return None
    d = local_dir(p)
    if d is None:
        return None
    u, t = d
    base, o, ref = p, 0.0, p
    group_n, groups, misses = 0, 1, 0
    r_band = max(float(np.hypot(*(p - c))), s)

    def radial_width(phi):
        ray = LineString([c, c + R * np.array([math.cos(phi), math.sin(phi)])])
        piece = poly.intersection(ray)
        parts = [q for q in getattr(piece, "geoms", [piece]) if q.geom_type == "LineString" and q.length > 0]
        return min(parts, key=lambda x: Point(c).distance(x)).length if parts else None

    widths = [w for w in (radial_width(phi0 + (k + 0.5) * extent / 24) for k in range(24)) if w]
    wide = bool(widths) and float(np.median(widths)) > WIDE_BAND * r_band
    if 2 * s / r_band >= half or wide:
        # Small circle (counterbore) or a band that is wide for its radius: the band turns faster than a group
        # can follow without gaps. Lay an even wheel of radial spokes instead (the shortest crossing everywhere);
        # their flow follows the spacing (tighter inside, wider outside).
        n = max(6, int(round(extent * r_band / s)))
        for i in range(n):
            phi = phi0 + (i + 0.5) * extent / n
            ray = LineString([c, c + R * np.array([math.cos(phi), math.sin(phi)])])
            cut = poly.intersection(ray)
            parts = [x for x in getattr(cut, "geoms", [cut]) if x.geom_type == "LineString" and x.length >= s]
            if parts:
                place([min(parts, key=lambda x: Point(c).distance(x))], np.array([math.cos(phi), math.sin(phi)]))
        return (lines, 1) if lines else None
    min_group = 2
    progress, last_ang = 0.0, math.atan2(p[1] - c[1], p[0] - c[0])
    for _ in range(200000):
        q = base + t * o
        free = free_parts(q, u, ref)
        if not free:
            misses += 1
            if misses > 6 or (closed and progress > 2 * math.pi - 4 * half and misses > 2):
                break
            ref = ref + t * s
            o += s
            continue
        misses = 0
        main = max(free, key=lambda x: x.length)
        mid = main.interpolate(0.5, normalized=True)
        m = np.array([mid.x, mid.y])
        if group_n >= min_group and lines:
            d = local_dir(m)
            if d is not None and math.acos(min(1.0, abs(float(np.dot(d[0], u))))) > half:
                # Turn towards the new direction over a few lines, each touching the previous line at one
                # pitch, so that no wedge between two lines gets wider than a third of a line.
                target_u, target_t = d
                delta = math.atan2(u[0] * target_u[1] - u[1] * target_u[0], float(np.dot(u, target_u)))
                L = max(main.length, s)
                step_max = math.asin(min(1.0, 0.33 * s / L))
                k_steps = max(1, math.ceil(abs(delta) / step_max))
                start_u = u
                for i in range(1, k_steps + 1):
                    a = delta * i / k_steps
                    u = np.array([start_u[0] * math.cos(a) - start_u[1] * math.sin(a),
                                  start_u[0] * math.sin(a) + start_u[1] * math.cos(a)])
                    t = np.array([-u[1], u[0]])
                    if np.dot(t, target_t) < 0:
                        t = -t
                    prev = np.asarray(lines[-1].coords)
                    base = m
                    o = float(((prev - base) @ t).max()) + s
                    if i == k_steps:
                        break                     # the last turn step is the first line of the new group
                    qk = base + t * o
                    turn = free_parts(qk, u, qk)
                    if not turn:
                        continue
                    place(turn, u)
                    mm = max(turn, key=lambda x: x.length).interpolate(0.5, normalized=True)
                    m = np.array([mm.x, mm.y])
                group_n, ref = 0, base + t * o
                groups += 1
                continue
        ang = math.atan2(m[1] - c[1], m[0] - c[0])
        progress += (ang - last_ang + math.pi) % (2 * math.pi) - math.pi
        last_ang = ang
        if progress > extent + 1e-6:
            break
        place(free, u)
        group_n += 1
        ref = m + t * s
        o += s
    if closed and len(lines) > 4:
        close_seam(lines)
    lines[:] = [ln for ln in lines if anchored(ln)]
    return (lines, groups) if lines else None


def line_pieces(lines, s, width_limits=(0.6, 1.5)):
    """Split lines into ~1 mm pieces; each piece's flow fills half the gap to its left and right neighbour."""
    grid = Grid(2.0)
    for ln in lines:
        grid.add(ln)
    ends = np.array([[*ln.coords[0], *ln.coords[-1]] for ln in lines]).reshape(-1, 4)
    out = []
    for k, ln in enumerate(lines):
        (x0, y0), (x1, y1) = ln.coords[0], ln.coords[-1]
        L = max(ln.length, 1e-9)
        ux, uy = (x1 - x0) / L, (y1 - y0) / L
        n = max(1, int(math.ceil(L / 1.0)))
        tt = np.linspace(0, 1, n + 1)
        px, py = x0 + (x1 - x0) * tt, y0 + (y1 - y0) * tt
        mx, my = (px[:-1] + px[1:]) / 2, (py[:-1] + py[1:]) / 2
        idx = [j for j in grid.near(ln, 1.6 * s) if j != k]
        left = np.full(n, s)
        right = np.full(n, s)
        if idx:
            e = ends[idx]
            ax, ay, dx, dy = e[:, 0], e[:, 1], e[:, 2] - e[:, 0], e[:, 3] - e[:, 1]
            dd = np.maximum(dx * dx + dy * dy, 1e-12)
            tq = np.clip(((mx[:, None] - ax) * dx + (my[:, None] - ay) * dy) / dd, 0, 1)
            qx, qy = ax + tq * dx - mx[:, None], ay + tq * dy - my[:, None]
            dist = np.hypot(qx, qy)
            side = ux * qy - uy * qx
            near_ = dist < 1.6 * s
            l_d = np.where(near_ & (side > 0), dist, np.inf).min(axis=1)
            r_d = np.where(near_ & (side <= 0), dist, np.inf).min(axis=1)
            left = np.where(np.isfinite(l_d), l_d, s)
            right = np.where(np.isfinite(r_d), r_d, s)
        flow = (left + right) / (2 * s)
        if width_limits is not None:
            flow = np.clip(flow, *width_limits)
        out.append([((px[i], py[i]), (px[i + 1], py[i + 1]), float(flow[i])) for i in range(n)])
    return out


def sector_fill(region, support, s, max_span, group_deg):
    """Fill every polygon of the bridge with march_fill. Returns [(LineString, span)] or None."""
    out, groups = [], 0
    for poly in polygons(region):
        res = march_fill(orient(poly, 1.0), s, group_deg)
        if res is None:
            return None
        out += res[0]
        groups += res[1]
    if not out:
        return None
    spans = runs_outside(out, support) if not support.is_empty else [ln.length for ln in out]
    if max(spans) > max_span:
        return None
    STATS["groups"] = groups
    return list(zip(out, spans))


def smooth_groove_rims(poly, pitch):
    """Remove pitch-scale scallops left by the original strokes along a narrow annulus."""
    if not isinstance(poly, Polygon) or len(poly.interiors) != 1:
        return None
    mean_perimeter = poly.length / 2
    mean_radius = mean_perimeter / (2 * math.pi)
    if poly.area / mean_perimeter >= WIDE_BAND * mean_radius:
        return None

    def smooth(rim):
        size = math.ceil(3 * rim.length / pitch)
        step = rim.length / size
        samples = shapely.get_coordinates(shapely.line_interpolate_point(rim, np.arange(size) * step))
        sigma = 1.35 * pitch / step
        radius = math.ceil(3 * sigma)
        offsets = np.arange(-radius, radius + 1)
        weights = np.exp(-0.5 * (offsets / sigma) ** 2)
        weights /= weights.sum()
        padded = np.pad(samples, ((radius, radius), (0, 0)), mode="wrap")
        return np.column_stack([np.convolve(column, weights, mode="valid") for column in padded.T])

    rounded = Polygon(smooth(poly.exterior), [smooth(poly.interiors[0])]).simplify(0.04 * pitch)
    # Keep real changes to the contour, such as a corner or a notch, out of the smoothing pass.
    if not rounded.is_valid or poly.hausdorff_distance(rounded) > 0.55 * pitch:
        return None
    return rounded


# ---------------------------------------------------------------- G-code writing

class BridgeSection:
    """Orca's bridge cross-section and the filament flow measured from the source moves."""

    def __init__(self, nozzle, width, height, thick, e_per_mm):
        self.width = width
        self.height = height
        self.thick = thick
        self.min_width = 0.8 * nozzle if thick else max(0.8 * nozzle, height)
        self.max_width = 1.5 * nozzle
        self.e_per_area = e_per_mm / self.area(width)

    def area(self, width):
        if self.thick:
            return (math.pi / 4) * width ** 2
        return self.height * (width - self.height * (1 - math.pi / 4))

    def width_from_area(self, area):
        if self.thick:
            return np.sqrt(area * (4 / math.pi))
        return area / self.height + self.height * (1 - math.pi / 4)


def bridge_section(moves, nozzles, thick, e_per_mm):
    first = moves[0]
    nozzle = (nozzles[0] if nozzles and len(set(nozzles)) == 1 else
              nozzles[first.tool] if first.tool is not None and first.tool < len(nozzles) else None)
    width, height = first.width, first.height
    if not nozzle or not height or not 0 < height <= width + 0.002:
        return None
    if any(abs(m.width - width) > 0.002 or m.height is None or abs(m.height - height) > 0.002 for m in moves):
        return None
    circular = thick and abs(width - height) <= 0.002
    section = BridgeSection(nozzle, width, height, circular, e_per_mm)
    return section if section.min_width <= section.max_width else None


def bridge_route(pieces, start, pitch, section):
    """Orient consecutive crossings and join nearby ends to print them in a continuous snake."""
    rows = []
    point = start
    for row in pieces:
        if math.dist(row[0][0], point) > math.dist(row[-1][1], point):
            row = [(b, a, flow) for a, b, flow in reversed(row)]
        if rows and 1e-4 <= math.dist(row[0][0], point) <= 2.5 * pitch:
            row = [(point, row[0][0], row[0][2] if section else 1.0), *row]
        rows.append(row)
        point = row[-1][1]
    return rows


def bounded_widths(rows, pitch, native_pitch, section, old_e):
    """Match the original filament budget while keeping every extrusion inside the nozzle limits."""
    segments = [piece for row in rows for piece in row]
    lengths = np.array([math.dist(a, b) for a, b, _flow in segments])
    widths = np.array([pitch * flow * section.width / native_pitch for _a, _b, flow in segments])
    requested = section.area(np.maximum(widths, section.min_width * 0.1 if section.thick else section.height))
    min_area, max_area = section.area(section.min_width), section.area(section.max_width)
    target = old_e / section.e_per_area
    total_length = lengths.sum()
    if total_length * max_area < 0.85 * target or total_length * min_area > 1.15 * target:
        return None

    lo, hi = 0.0, max_area / requested.min()
    for _ in range(28):
        factor = (lo + hi) / 2
        total = np.sum(lengths * np.clip(factor * requested, min_area, max_area))
        if total < target:
            lo = factor
        else:
            hi = factor
    areas = np.clip((lo + hi) / 2 * requested, min_area, max_area)
    widths = iter(np.round(section.width_from_area(areas), 4) / pitch)
    return [[(a, b, float(next(widths))) for a, b, _flow in row] for row in rows]


class Writer:
    def __init__(self, x, y, rel_e, e_abs, cfg):
        self.x, self.y = x, y
        self.rel_e, self.e = rel_e, e_abs
        self.out = []
        self.f = None
        self.retract = cfg["retract"]
        self.retract_f = cfg["retract_f"]
        self.deretract_f = cfg["deretract_f"]
        self.travel_f = cfg["travel_f"]
        self.min_travel = cfg["min_travel"]
        self.extruded = 0.0
        self.width = None
        self.height = None

    def _e(self, de):
        if self.rel_e:
            return f"E{de:.5f}"
        self.e += de
        return f"E{self.e:.5f}"

    def travel(self, x, y):
        d = math.hypot(x - self.x, y - self.y)
        if d < 1e-4:
            return
        hop = d > self.min_travel and self.retract > 0
        if hop:
            self.out.append(f"G1 {self._e(-self.retract)} F{self.retract_f:.0f}")
        self.out.append(f"G1 X{x:.3f} Y{y:.3f} F{self.travel_f:.0f}")
        if hop:
            self.out.append(f"G1 {self._e(self.retract)} F{self.deretract_f:.0f}")
        self.f = None
        self.x, self.y = x, y

    def extrude(self, x, y, e_per_mm, flow, f):
        d = math.hypot(x - self.x, y - self.y)
        if d < 1e-4:
            return
        speed = "" if self.f == f else f" F{f:g}"
        self.f = f
        de = d * e_per_mm * flow
        self.extruded += de
        self.out.append(f"G1 X{x:.3f} Y{y:.3f} {self._e(de)}{speed}")
        self.x, self.y = x, y


def bridge_regions(block):
    """Pair each polygon with its original, consecutive extrusion moves."""
    lines = [LineString(m.pts) for m in block.moves]
    pitch = pitch_of(block.moves, block.width * 0.9)
    region = shapely.union_all(shapely.buffer(lines, pitch * 0.55, quad_segs=4))
    region = opening(region.buffer(0.05).buffer(-0.05), 0.1).simplify(0.02)
    components = polygons(region)
    if len(components) <= 1:
        return [(region, block.moves)]

    midpoints = shapely.line_interpolate_point(lines, 0.5, normalized=True)
    island_indices = shapely.STRtree(components).nearest(midpoints)
    islands = {}
    for index, run in groupby(range(len(lines)), key=island_indices.__getitem__):
        islands.setdefault(index, []).append(list(run))

    result = []
    for index, runs in islands.items():
        poly = components[index]
        # If Orca interleaves islands, or extrudes across their boundary, the original moves are retained.
        if len(runs) != 1:
            result.append((poly, []))
            continue
        run = runs[0]
        if not shapely.covers(poly.buffer(pitch), [lines[i] for i in run]).all():
            result.append((poly, []))
            continue
        result.append((poly, [block.moves[i] for i in run]))
    return result


def plan_block(moves, region, support, s0, opts, nozzles=(), thick=False):
    """Build the new paths for one bridge island."""
    s = s0 * opts["spacing_percent"] / 100.0
    old_lines = [LineString(m.pts) for m in moves]
    long_ = [m.e / line.length for m, line in zip(moves, old_lines) if line.length > 1.0 and m.e > 0]
    if not long_:
        return None
    native_flow = float(np.median(long_))
    section = bridge_section(moves, nozzles, thick, native_flow)
    if nozzles and section is None:
        return {"kept": "bridge nozzle or cross-section"}
    e_per_mm = native_flow * s / s0
    speed = max(m.f for m in moves)
    old_span = max(runs_outside(old_lines, support), default=0.0)
    # Lines longer than the allowed span are still worth it when they at least halve Orca's longest span
    # (a 30 mm wide ring: 118 mm -> 30 mm).
    limit = max(opts["max_span_mm"], 0.5 * old_span)
    smoothed = smooth_groove_rims(region, s0)
    outlines = (smoothed, region) if smoothed is not None else (region,)
    orig_cov, orig_gap = None, None
    cannot_fit_widths = False
    for outline in outlines:
        lines_ = sector_fill(outline, support, s, limit, opts["group_angle_deg"])
        if lines_ is None:
            continue
        crossings = [ln for ln, _ in lines_]
        smooth = outline is smoothed
        if smooth:
            ends = shapely.points([pt for ln in crossings for pt in (ln.coords[0], ln.coords[-1])])
            if not shapely.covers(support, ends).all():
                continue
        pieces = line_pieces(crossings, s, None if section else (0.6, 1.5))
        first = moves[0]
        rows = bridge_route(pieces, (first.x0, first.y0), s, section)
        if section:
            rows = bounded_widths(rows, s, s0, section, sum(m.e for m in moves))
            if rows is None:
                cannot_fit_widths = True
                continue
        cov, max_gap = coverage(region, [pc for line in (rows if section else pieces) for pc in line], s)
        if orig_cov is None:
            orig = [(a, b, 1.0) for m in moves for a, b in zip(m.pts, m.pts[1:])]
            orig_cov, orig_gap = coverage(region, orig, s0)
        plan = {"pitch": s, "e_per_mm": e_per_mm, "speed": speed, "lines": lines_, "rows": rows, "section": section,
                "groups": STATS.get("groups", 0), "coverage": cov, "max_gap": max_gap,
                "orig_coverage": orig_cov, "orig_gap": orig_gap, "old_span": old_span,
                "new_span": max(sp for _, sp in lines_), "spokes": len(lines_), "area": region.area}
        if not smooth or (coverage_passes(plan, opts) and plan["new_span"] <= old_span + s0):
            plan["smoothed_rims"] = smooth
            return plan
    return {"kept": "bridge width or flow"} if cannot_fit_widths else None


def coverage_passes(plan, opts):
    need = min(opts["min_coverage_percent"], plan["orig_coverage"] - 1.0)
    max_gap = max(1.2 * plan["pitch"], 1.5 * plan["orig_gap"])
    return plan["coverage"] >= need and plan["max_gap"] <= max_gap


def bridge_controls(lines, moves):
    """Return the controls to re-emit, or None if the range has motion or state we cannot replace."""
    first, last = moves[0], moves[-1]
    if not first.abs_xy or any(m.z != first.z for m in moves):
        return None
    # Orca's retract/prime pairs can be discarded between paths, as long as they balance.
    if abs(last.e_before + last.e - first.e_before - sum(m.e for m in moves)) > 0.05:
        return None
    controls = []
    for index in range(first.idx, last.idx + 1):
        raw = lines[index]
        code = raw.partition(";")[0].strip()
        if not code:
            continue
        head = code.split(None, 1)[0].upper()
        if head in BRIDGE_CONTROLS:
            controls.append(raw.rstrip("\r\n"))
        elif head not in ("G0", "G1", "G2", "G3"):
            return None
        elif head in ("G2", "G3") or index == first.idx:
            words = dict(WORD.findall(code[len(head):].upper()))
            if (index == first.idx and "Z" in words) or (head in ("G2", "G3") and not ("I" in words or "J" in words)):
                return None
    return controls


def _emit(moves, width_tag, controls, plan, restore_e, cfg):
    first, last = moves[0], moves[-1]
    w = Writer(first.x0, first.y0, first.rel_e, first.e_before, cfg)
    s = plan["pitch"]
    section = plan["section"]
    height_tag = "; LAYER_HEIGHT: " if width_tag.startswith("; ") else ";HEIGHT:"
    head = [f"; Radial Bridges: {plan['spokes']} lines in {plan['groups']} groups, "
            f"longest span {plan['old_span']:.1f} -> {plan['new_span']:.1f} mm, coverage {plan['coverage']:.1f}%",
            *controls]
    f = plan["speed"]
    for seq in plan["rows"]:
        w.travel(*seq[0][0])
        for _q0, q1, fl in seq:
            width = round(s * fl, 4 if section else 2)
            if width != w.width:
                w.out.append(f"{width_tag}{width:g}")
                w.width = width
            e_per_mm = plan["e_per_mm"] * fl
            if section:
                e_per_mm = section.e_per_area * section.area(width)
                if section.thick and width != w.height:
                    w.out.append(f"{height_tag}{width:g}")
                    w.height = width
            w.extrude(q1[0], q1[1], e_per_mm, 1.0, f)
    w.travel(last.x1, last.y1)
    if restore_e:
        w.out.append(f"G92 E{last.e_before + last.e:.5f}")
    if w.f != last.f:
        w.out.append(f"G1 F{last.f:g}")
    if w.width != last.width:
        w.out.append(f"{width_tag}{last.width:g}")
    if w.height is not None and w.height != last.height:
        w.out.append(f"{height_tag}{last.height:g}")
    return head + w.out, w.extruded


def emit(moves, width_tag, controls, plan, restore_e, cfg):
    """Write the new bridge; material is matched to Orca's bridge (within +-15 %)."""
    lines_, extruded = _emit(moves, width_tag, controls, plan, restore_e, cfg)
    e_old = sum(m.e for m in moves)
    factor = min(1.15, max(0.87, e_old / max(extruded, 1e-9)))
    if not plan["section"] and abs(factor - 1) > 0.005:
        lines_, extruded = _emit(moves, width_tag, controls, dict(plan, e_per_mm=plan["e_per_mm"] * factor), restore_e, cfg)
    plan["material_percent"] = 100.0 * extruded / max(e_old, 1e-9)
    return lines_


def machine_cfg(cfg):
    retract = first_number(cfg.get("retraction_length"), 0.8)
    fr = cfg.get("filament_retraction_length")
    if fr and first_number(fr, None) is not None and "nil" not in fr:
        retract = first_number(fr, retract)
    rf = first_number(cfg.get("retraction_speed"), 30.0)
    df = first_number(cfg.get("deretraction_speed"), 0.0) or rf
    return {"retract": max(0.0, min(retract, 10.0)), "retract_f": rf * 60, "deretract_f": df * 60,
            "travel_f": min(first_number(cfg.get("travel_speed"), 150.0), 500.0) * 60,
            "min_travel": max(first_number(cfg.get("retraction_minimum_travel"), 1.0), 0.5)}


def matches_extra_layer(region, previous_regions, pitch):
    """Match the current island against the just-printed bridge areas, even if Orca split or merged them."""
    if not previous_regions:
        return False
    previous = shapely.union_all(previous_regions).buffer(pitch)
    return region.intersection(previous).area >= 0.95 * region.area


def bridge_footprint(plan):
    segments = [piece for row in plan["rows"] for piece in row]
    paths = shapely.linestrings([[a, b] for a, b, _flow in segments])
    radii = [plan["pitch"] * flow / 2 for _a, _b, flow in segments]
    return shapely.union_all(shapely.buffer(paths, radii, quad_segs=3))


def floating_wall_loops(paths, below):
    """Find complete printed wall loops with virtually no contact to the layer below."""
    near_below = {}
    loops = []
    for role, width, points in paths:
        if role not in WALLS or len(points) < 4 or np.linalg.norm(points[0] - points[-1]) > width:
            continue
        loop = LineString(points)
        if loop.length < 4 * width:
            continue
        if width not in near_below:
            near_below[width] = below.buffer(width / 3)
            shapely.prepare(near_below[width])
        supported = near_below[width]
        if supported.disjoint(loop) or (not supported.covers(loop)
                                         and loop.intersection(supported).length <= 0.1 * loop.length):
            loops.append((loop, width))
    return loops


def touches_wall_loop(region, loops):
    # The reconstructed infill outline stops just before the neighboring wall's centerline.
    return any(region.distance(loop) <= width for loop, width in loops)


def bridge_replacement(lines, block, region, moves, support, previous, walls, protected, opts, mcfg,
                       contains_absolute_e, nozzles, thick):
    info = {"layer": block.layer, "line": block.first + 1, "feature": block.feature, "area": round(region.area, 1)}
    if region.area < opts["min_area_mm2"]:
        return dict(info, result="kept (small)"), None
    if not moves:
        return dict(info, result="kept (interleaved islands)"), None
    first, last = moves[0], moves[-1]
    info.update({"start_line": first.idx + 1, "end_line": last.idx + 1})
    floating, native_support = protected
    if touches_wall_loop(region, floating):
        return dict(info, result="kept (unsupported wall)"), None
    if touches_wall_loop(region, native_support):
        return dict(info, result="kept (native counterbore support)"), None
    controls = bridge_controls(lines, moves)
    if controls is None:
        return dict(info, result="kept (motion state)"), None

    s0 = pitch_of(moves, first.width * 0.9)
    try:
        follows_radial = matches_extra_layer(region, [outline for outline, _ in previous], s0)
        if follows_radial:
            replaced_base = shapely.union_all([outline for outline, _ in previous]).buffer(0.25 * s0)
            support = shapely.union_all([safe_difference(support, replaced_base), walls,
                                        *(printed for _, printed in previous)])
        plan = plan_block(moves, region, support, s0, opts, nozzles, thick)
    except (ValueError, shapely.errors.GEOSException) as exc:
        return dict(info, result=f"kept (error: {exc})"), None
    if plan is None:
        return dict(info, result="kept (no data)"), None
    if "kept" in plan:
        return dict(info, result=f"kept ({plan['kept']})"), None

    info.update({k: round(plan[k], 2) for k in ("coverage", "orig_coverage", "old_span", "new_span", "max_gap")})
    info.update({"lines": plan["spokes"], "groups": plan["groups"]})
    improves_span = plan["old_span"] > max(3.0, plan["new_span"] * 1.2 + 1.0)
    reinforces = follows_radial and plan["new_span"] <= plan["old_span"] + s0
    if not coverage_passes(plan, opts):
        return dict(info, result="kept (coverage)"), None
    if not (improves_span or reinforces):
        return dict(info, result="kept (Orca already short)"), None

    nl = "\r\n" if lines[first.idx].endswith("\r\n") else "\n"
    width_tag = "; LINE_WIDTH: " if block.bbl_tags else ";WIDTH:"
    restore_e = not first.rel_e or contains_absolute_e
    new = emit(moves, width_tag, controls, plan, restore_e, mcfg)
    if plan["section"] and not 85.0 <= plan["material_percent"] <= 115.0:
        return dict(info, result="kept (bridge width or flow)"), None
    info.update(material_percent=round(plan["material_percent"], 1), result="replaced")
    if plan["smoothed_rims"]:
        info["smoothed_rims"] = True
    if follows_radial:
        info["extra_bridge_layer"] = True
    return info, (last.idx, [t + nl for t in new], plan)


def process_lines(lines, options=None):
    """Return (new_lines, report). lines keep their line endings."""
    opts = settings(options)
    if any(l.startswith(MARK) for l in lines[-50:]) or any(l.startswith(MARK) for l in lines[:50]):
        return lines, {"skipped": "already processed", "changed": 0, "blocks": []}
    if not opts["enabled"]:
        return lines, {"skipped": "disabled", "changed": 0, "blocks": []}
    cfg = read_config(lines)
    mcfg = machine_cfg(cfg)
    nozzles = tuple(first_number(value, None)
                    for value in re.split(r"[,;]", cfg["nozzle_diameter"])) if "nozzle_diameter" in cfg else ()
    nozzles = tuple(nozzle if nozzle is not None and nozzle > 0 else None for nozzle in nozzles)
    thick_by_role = {
        False: cfg.get("thick_bridges") == "1",
        True: cfg.get("thick_internal_bridges") == "1",
    }
    extra_roles = EXTRA_BRIDGE_ROLES.get(cfg.get("enable_extra_bridge_layer"), ())
    preserve_counterbore_support = cfg.get("counterbore_hole_bridging") in COUNTERBORE_SUPPORT
    layers, blocks, _last_mode = parse(lines, opts["include_internal"])
    # A reset keeps future absolute moves synchronized even if this island was printed in relative mode.
    absolute_e_command = re.compile(r"^\s*M82(?=\s|;|$)", re.IGNORECASE)
    contains_absolute_e = any(absolute_e_command.match(line) for line in lines)
    replace = {}
    report = []
    cache = {}
    radial_regions = {}
    for b in blocks:
        if b.layer not in cache:
            below = footprint(layers[b.layer - 1]) if b.layer > 0 else Polygon()
            walls = footprint([p for p in layers[b.layer] if p[0] in WALLS])
            floating = floating_wall_loops(layers[b.layer], below) if b.layer > 0 else []
            # Orca's partial or sacrificial bridge can carry wall loops only printed on the next layer.
            future = (floating_wall_loops(layers[b.layer + 1], below)
                      if preserve_counterbore_support and 0 < b.layer < len(layers) - 1 else [])
            cache[b.layer] = shapely.union_all([below, walls]), walls, (floating, future)
        support, walls, protected = cache[b.layer]
        internal = b.feature in INTERNAL_BRIDGE
        follow_enabled = b.feature in extra_roles
        previous = radial_regions.get((b.layer - 1, b.object_name, internal), ()) if follow_enabled else ()
        try:
            candidates = bridge_regions(b)
        except (ValueError, shapely.errors.GEOSException) as exc:
            report.append({"layer": b.layer, "line": b.first + 1, "feature": b.feature,
                           "result": f"kept (error: {exc})"})
            continue
        for region, moves in candidates:
            info, replacement = bridge_replacement(lines, b, region, moves, support, previous, walls, protected,
                                                   opts, mcfg, contains_absolute_e, nozzles, thick_by_role[internal])
            report.append(info)
            if replacement is None:
                continue
            last, rewritten, plan = replacement
            replace[moves[0].idx] = last, rewritten
            if follow_enabled:
                try:
                    printed = bridge_footprint(plan)
                except shapely.errors.GEOSException:
                    continue
                radial_regions.setdefault((b.layer, b.object_name, internal), []).append((region, printed))
    if not replace:
        return lines, {"changed": 0, "blocks": report}
    out = []
    i = 0
    n = len(lines)
    while i < n:
        if i in replace:
            last, new = replace[i]
            out.extend(new)
            i = last + 1
            continue
        out.append(lines[i])
        i += 1
    nl = "\r\n" if lines[0].endswith("\r\n") else "\n"
    out.append(f"{MARK}{VERSION} | {len(replace)} bridges reworked{nl}")
    return out, {"changed": len(replace), "blocks": report}


def process_file(path, options=None):
    path = os.path.abspath(os.fspath(path))
    with open(path, "rb") as fh:
        head = fh.read(256)
        if b"\0" in head or head.startswith(b"GCDE"):
            return {"skipped": "binary G-code", "changed": 0, "blocks": []}
        fh.seek(0)
        lines = fh.read().decode("latin-1").splitlines(keepends=True)
    out, report = process_lines(lines, options)
    if report.get("changed"):
        tmp = path + ".radial-tmp"
        with open(tmp, "wb") as fh:
            fh.write("".join(out).encode("latin-1"))
        os.replace(tmp, path)
    return report


def summary(report):
    if report.get("skipped"):
        return f"Radial Bridges: {report['skipped']}."
    kept = sum(1 for b in report["blocks"] if b.get("result", "").startswith("kept"))
    changed = report["changed"]
    noun = "bridge" if changed == 1 else "bridges"
    return f"Radial Bridges: {changed} {noun} reworked, {kept} kept."


# ---------------------------------------------------------------- OrcaSlicer 2.5 plugin

if orca is not None:
    CONFIG_PAGE = """<!doctype html><html><head><meta charset="utf-8"><style>
:root{color-scheme:light dark;font:14px/1.45 "Segoe UI",sans-serif}body{margin:0;padding:12px;background:Canvas;color:CanvasText}
.row{display:grid;grid-template-columns:1fr 6.5rem;gap:1rem;align-items:center;margin:.6rem 0}
input[type=number]{width:5.5rem;padding:.3rem}label{font-weight:600}small{opacity:.75;display:block}
button{font:inherit;padding:.35rem .8rem;margin-right:.4rem}</style></head><body><form id="f">
<label><input type="checkbox" id="enabled"> <span data-t="on"></span></label>
<div class="row"><label for="max_span_mm" data-t="span"></label><input id="max_span_mm" type="number" min="3" max="120" step="1"></div>
<small data-t="spanHelp"></small>
<div class="row"><label for="group_angle_deg" data-t="ring"></label><input id="group_angle_deg" type="number" min="2" max="45" step="1"></div>
<div class="row"><label for="spacing_percent" data-t="pitch"></label><input id="spacing_percent" type="number" min="50" max="200" step="1"></div>
<label><input type="checkbox" id="include_internal"> <span data-t="internal"></span></label>
<p><button type="button" id="save" data-t="save"></button><button type="button" id="reset" data-t="reset"></button></p>
<p id="status" role="status"></p></form><script>
const D=__DEFAULTS__,de=(__LANG__||navigator.language).toLowerCase().startsWith("de");
const T=de?{on:"Radialbrücken aktiv",span:"Längste freie Linie (mm)",spanHelp:"Brücken mit längeren Linien behalten Orcas Muster, außer die neuen Linien halbieren Orcas längste Spannweite mindestens.",ring:"Neue Gruppe alle (Grad)",pitch:"Linienabstand (% von Orca)",internal:"Auch innere Brücken (über Füllung)",save:"Übernehmen",reset:"Standard",ok:"Übernommen. Prozessprofil speichern, um es zu behalten."}
:{on:"Radial Bridges enabled",span:"Longest free span (mm)",spanHelp:"Bridges with longer lines keep Orca's pattern, unless the new lines at least halve Orca's longest span.",ring:"New group every (degrees)",pitch:"Line pitch (% of Orca)",internal:"Also internal bridges (over infill)",save:"Apply",reset:"Defaults",ok:"Applied. Save the process preset to keep it."};
document.querySelectorAll("[data-t]").forEach(e=>e.textContent=T[e.dataset.t]);
const api=window.orca,$=id=>document.getElementById(id),keys=["max_span_mm","group_angle_deg","spacing_percent"];
function show(c){c={...D,...c};$("enabled").checked=c.enabled;$("include_internal").checked=c.include_internal;keys.forEach(k=>$(k).value=c[k]);}
$("save").onclick=()=>{if(!$("f").reportValidity())return;const c={enabled:$("enabled").checked,include_internal:$("include_internal").checked};
keys.forEach(k=>c[k]=$(k).valueAsNumber);api.saveConfig(c);$("status").textContent=T.ok;};
$("reset").onclick=()=>show(D);api.onConfig(show);</script></body></html>"""

    def _decoded(value):
        if isinstance(value, dict):
            return value
        if not value:
            return {}
        try:
            v = json.loads(value)
            return v if isinstance(v, dict) else {}
        except (TypeError, ValueError):
            return {}

    class RadialBridges(orca.slicing.SlicingPipelineCapabilityBase):
        def get_name(self):
            return "Radial Bridges"

        def get_default_config(self):
            return dict(DEFAULTS)

        def has_config_ui(self):
            return True

        def get_config_ui(self):
            try:
                language = orca.host.app_info().get("language", "")
            except RuntimeError:
                language = ""
            return CONFIG_PAGE.replace("__LANG__", json.dumps(language)).replace("__DEFAULTS__", json.dumps(DEFAULTS))

        def execute(self, ctx):
            if ctx.step != orca.slicing.Step.psGCodePostProcess:
                return orca.ExecutionResult.success()
            try:
                report = process_file(ctx.gcode_path, _decoded(self.get_config()))
                try:
                    with open(os.path.join(orca.host.plugin.storage(), "last-report.json"), "w", encoding="utf-8") as fh:
                        json.dump(report, fh, indent=1)
                except (OSError, RuntimeError):
                    pass
                return orca.ExecutionResult.success(summary(report))
            except (OSError, ValueError, TypeError) as exc:
                return orca.ExecutionResult.failure(orca.PluginResult.RecoverableError, str(exc))

    class AddToProcess(orca.script.ScriptPluginCapabilityBase):
        def get_name(self):
            return "Radial Bridges - Add to process"

        def execute(self):
            try:
                edit = orca.host.preset.process.begin_update()
                bundle = orca.host.preset_bundle()
                preset = bundle.current_process_preset()
                if preset.name != edit.target_name:
                    raise ValueError("The selected process changed. Run the command again.")
                current = preset.config_value("slicing_pipeline_plugin")
                if current is None:
                    current = bundle.full_config_value("slicing_pipeline_plugin") or ""
                items = re.findall(r'"(?:\\.|[^"\\])*"|[^;"]+', current)
                if any(i.strip('"') == "Radial Bridges" for i in items):
                    return orca.ExecutionResult.success("Radial Bridges is already in this process.")
                updated = "Radial Bridges" if current in ("", '""') else current + ";Radial Bridges"
                edit.set("slicing_pipeline_plugin", updated)
                edit.commit()
                return orca.ExecutionResult.success("Radial Bridges added. Save the process preset to keep it.")
            except (ValueError, RuntimeError) as exc:
                return orca.ExecutionResult.failure(orca.PluginResult.RecoverableError, str(exc))

    @orca.plugin
    class RadialBridgesPlugin(orca.base):
        def register_capabilities(self):
            orca.register_capability(RadialBridges)
            orca.register_capability(AddToProcess)


# ---------------------------------------------------------------- command line

def main(argv):
    """python orca_radial_bridges_any.py [settings.json] <file.gcode>  (any order; Orca appends the G-code path).

    Without a settings file on the command line, settings.json next to this script is used if present.
    """
    args = argv[1:]
    jsons = [a for a in args if a.lower().endswith(".json")]
    files = [a for a in args if not a.lower().endswith(".json")]
    if not files:
        print(__doc__)
        return 2
    if not jsons:
        local = os.path.join(os.path.dirname(os.path.abspath(__file__)), "settings.json")
        jsons = [local] if os.path.exists(local) else []
    options = {}
    if jsons:
        with open(jsons[0], encoding="utf-8") as fh:
            options = json.load(fh)
    report = process_file(files[-1], options)
    print(summary(report))
    for b in report.get("blocks", []):
        print(" ", json.dumps(b))
    return 0


if __name__ == "__main__" and orca is None:
    sys.exit(main(sys.argv))
