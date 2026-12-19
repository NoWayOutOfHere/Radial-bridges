"""Build STL test parts for radial bridging (needs shapely >= 2.1, numpy).

Each part is a stack of prisms; every prism is a 2D shapely polygon (holes allowed)
extruded between two heights. Prisms only touch, they never overlap.

    python make_test_models.py <output folder>
"""
import math
import os
import struct
import sys

import numpy as np
import shapely
from shapely.geometry import Point, Polygon
from shapely.ops import unary_union

RES = 96  # segments per full circle


def circle(r, c=(0.0, 0.0)):
    return Point(c).buffer(r, quad_segs=RES // 4)


def ring(r_out, r_in, c=(0.0, 0.0)):
    return circle(r_out, c).difference(circle(r_in, c))


def polar(r, deg):
    return (r * math.cos(math.radians(deg)), r * math.sin(math.radians(deg)))


def prism_triangles(poly, z0, z1):
    tris = []
    for part in getattr(poly, "geoms", [poly]):
        part = shapely.set_precision(part, 1e-4)
        for t in shapely.constrained_delaunay_triangles(part).geoms:
            a, b, c = list(t.exterior.coords)[:3]
            # counter-clockwise from above for the top face
            if (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) < 0:
                b, c = c, b
            tris.append(((a[0], a[1], z1), (b[0], b[1], z1), (c[0], c[1], z1)))
            tris.append(((a[0], a[1], z0), (c[0], c[1], z0), (b[0], b[1], z0)))
        for k, r in enumerate([part.exterior, *part.interiors]):
            pts = list(r.coords)
            ccw = r.is_ccw
            outward_ccw = ccw if k == 0 else not ccw  # walk so the material is on the left
            if not outward_ccw:
                pts = pts[::-1]
            for p, q in zip(pts, pts[1:]):
                tris.append(((p[0], p[1], z0), (q[0], q[1], z0), (q[0], q[1], z1)))
                tris.append(((p[0], p[1], z0), (q[0], q[1], z1), (p[0], p[1], z1)))
    return tris


def write_stl(path, prisms):
    tris = []
    for poly, z0, z1 in prisms:
        tris += prism_triangles(poly, z0, z1)
    with open(path, "wb") as f:
        f.write(b"radial bridge test".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for a, b, c in tris:
            n = np.cross(np.subtract(b, a), np.subtract(c, a))
            n = n / (np.linalg.norm(n) or 1)
            f.write(struct.pack("<12fH", *n, *a, *b, *c, 0))
    return len(tris)


def disc_test(scale_r=40.0):
    """Upside-down cup: outer wall, centre tube, four columns, then a roof with a centre hole.

    A round deck layout (Ø202, hole Ø22, four Ø9 columns at r67), scaled to r=scale_r.
    """
    k = scale_r / 101.0
    wall = ring(scale_r, scale_r - 2.0)
    tube = ring(11.0 + 2.0, 11.0)
    cols = [circle(4.5, polar(67.0 * k, a)) for a in (45, 135, 225, 315)]
    base = unary_union([wall, tube, *cols])
    roof = circle(scale_r).difference(circle(11.0))
    for a in (45, 135, 225, 315):
        roof = roof.difference(circle(1.7, polar(67.0 * k, a)))
    return [(base, 0.0, 8.0), (roof, 8.0, 10.0)]


def groove_test():
    """Narrow ring bridges like the deck: a ring groove (roof 2.4 mm wide) and counterbores."""
    r = 40.0
    body = circle(r).difference(circle(11.0))
    groove = ring(37.2, 34.8)
    heads = [circle(3.5, polar(26.0, a)) for a in (45, 135, 225, 315)]
    holes = [circle(1.7, polar(26.0, a)) for a in (45, 135, 225, 315)]
    lower = body.difference(unary_union([groove, *heads]))
    upper = body.difference(unary_union(holes))
    return [(lower, 0.0, 2.2), (upper, 2.2, 4.4)]


def hollow_ring_test(r_out=100.0, r_hole=25.0, cav_out=75.0, cav_in=45.0):
    """Large closed disc with a hidden ring-shaped cavity (30 mm wide). Its roof is one wide ring
    bridge, like a tester's Ø 200+ part: Orca's straight lines there span up to ~120 mm."""
    body = circle(r_out).difference(circle(r_hole))
    middle = body.difference(ring(cav_out, cav_in))
    return [(body, 0.0, 3.0), (middle, 3.0, 9.0), (body, 9.0, 12.0)]


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    os.makedirs(out, exist_ok=True)
    for name, prisms in (("rundbruecke_d80.stl", disc_test(40.0)),
                         ("rundbruecke_d202.stl", disc_test(101.0)),
                         ("ringnut_senkungen_d80.stl", groove_test()),
                         ("hohlring_d200.stl", hollow_ring_test())):
        n = write_stl(os.path.join(out, name), prisms)
        print(name, n, "triangles")
