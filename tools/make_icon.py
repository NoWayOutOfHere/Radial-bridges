"""Draw the plugin icon (SVG + 512 px PNG) from geometry: a round gap bridged by radial spokes.

Grey ring and centre boss = material the bridge rests on; blue spokes = bridge lines crossing the gap on the
shortest path. Every second spoke starts at the outer wall and stops halfway: that is how the plugin fills
the wedges between diverging spokes. Needs numpy only.
"""
import math
import os
import struct
import sys
import zlib

import numpy as np

S = 512
C = S / 2
R_OUT, R_WALL = 200, 26          # outer wall: R_OUT - R_WALL .. R_OUT
R_BOSS, R_HOLE = 66, 26          # centre boss with a hole
N = 24                           # full spokes; as many half spokes in between
GAP_IN, GAP_OUT = R_BOSS, R_OUT - R_WALL
HALF_START = (GAP_IN + GAP_OUT) / 2 + 8
W_SPOKE = 13
# Palette: flat petrol background, off-white subject, mint accent
BG_IN = BG_OUT = (9, 61, 69)            # #093d45
WALL_IN = WALL_OUT = (245, 255, 247)    # #f5fff7
BLUE_IN = BLUE_OUT = (96, 217, 191)     # #60d9bf


def spokes():
    for k in range(N):
        a = 2 * math.pi * k / N - math.pi / 2
        yield a, GAP_IN - 3, GAP_OUT + 3
        b = a + math.pi / N
        yield b, HALF_START, GAP_OUT + 3


def mix(c0, c1, t):
    return tuple(round(c0[i] + (c1[i] - c0[i]) * t) for i in range(3))


def svg():
    p = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{S}" height="{S}" viewBox="0 0 {S} {S}">',
         "<title>Radial Bridges</title>",
         "<defs>",
         f'<radialGradient id="bg" cx="50%" cy="45%" r="70%"><stop offset="0" stop-color="rgb{BG_IN}"/>'
         f'<stop offset="1" stop-color="rgb{BG_OUT}"/></radialGradient>',
         f'<radialGradient id="wall" cx="50%" cy="50%" r="50%"><stop offset="0.85" stop-color="rgb{WALL_IN}"/>'
         f'<stop offset="1" stop-color="rgb{WALL_OUT}"/></radialGradient>',
         f'<radialGradient id="spoke" gradientUnits="userSpaceOnUse" cx="{C}" cy="{C}" r="{GAP_OUT}">'
         f'<stop offset="{GAP_IN / GAP_OUT:.3f}" stop-color="rgb{BLUE_IN}"/>'
         f'<stop offset="1" stop-color="rgb{BLUE_OUT}"/></radialGradient>',
         "</defs>",
         f'<rect x="4" y="4" width="{S - 8}" height="{S - 8}" rx="104" fill="rgb{BG_IN}"/>',
         f'<circle cx="{C}" cy="{C}" r="{R_OUT - R_WALL / 2}" fill="none" stroke="url(#wall)" stroke-width="{R_WALL}"/>']
    for a, r0, r1 in spokes():
        p.append(f'<line x1="{C + r0 * math.cos(a):.1f}" y1="{C + r0 * math.sin(a):.1f}" '
                 f'x2="{C + r1 * math.cos(a):.1f}" y2="{C + r1 * math.sin(a):.1f}" stroke="url(#spoke)" '
                 f'stroke-width="{W_SPOKE}" stroke-linecap="round"/>')
    p.append(f'<circle cx="{C}" cy="{C}" r="{R_BOSS}" fill="rgb{WALL_IN}"/>')
    p.append(f'<circle cx="{C}" cy="{C}" r="{R_HOLE}" fill="rgb{BG_OUT}"/>')
    p.append("</svg>")
    return "\n".join(p)


def png(path, ss=4):
    n = S * ss
    yy, xx = (np.mgrid[0:n, 0:n] + 0.5) / ss
    d = np.hypot(xx - C, yy - C)
    img = np.zeros((n, n, 3), dtype=np.float32)
    # background: rounded square with a soft radial gradient
    m, r = 4, 104
    qx, qy = np.clip(xx, m + r, S - m - r), np.clip(yy, m + r, S - m - r)
    alpha = ((np.hypot(xx - qx, yy - qy) <= r) & (xx >= m) & (xx <= S - m) & (yy >= m) & (yy <= S - m)).astype(np.float32)
    t = np.clip(np.hypot(xx - C, yy - C * 0.9) / (S * 0.7), 0, 1)[..., None]
    img[:] = np.array(BG_IN) * (1 - t) + np.array(BG_OUT) * t
    # outer wall with a slight edge shading
    ring = (d >= R_OUT - R_WALL) & (d <= R_OUT)
    tw = np.clip((d - (R_OUT - R_WALL)) / R_WALL, 0, 1)[..., None]
    img[ring] = (np.array(WALL_IN) * (1 - tw) + np.array(WALL_OUT) * tw)[ring]
    # spokes, blue gradient from the centre outwards
    tb = np.clip((d - GAP_IN) / (GAP_OUT - GAP_IN), 0, 1)[..., None]
    blue = np.array(BLUE_IN) * (1 - tb) + np.array(BLUE_OUT) * tb
    mask = np.zeros((n, n), dtype=bool)
    for a, r0, r1 in spokes():
        x0, y0 = C + r0 * math.cos(a), C + r0 * math.sin(a)
        x1, y1 = C + r1 * math.cos(a), C + r1 * math.sin(a)
        vx, vy = x1 - x0, y1 - y0
        tt = np.clip(((xx - x0) * vx + (yy - y0) * vy) / (vx * vx + vy * vy), 0, 1)
        mask |= np.hypot(xx - (x0 + tt * vx), yy - (y0 + tt * vy)) <= W_SPOKE / 2
    img[mask] = blue[mask]
    # centre boss with hole
    img[d <= R_BOSS] = WALL_IN
    img[d <= R_HOLE] = BG_OUT
    rgba = np.concatenate([img, alpha[..., None] * 255], axis=2)
    rgba = rgba.reshape(S, ss, S, ss, 4).mean(axis=(1, 3)).round().astype(np.uint8)
    raw = b"".join(b"\0" + rgba[y].tobytes() for y in range(S))

    def chunk(tag, data):
        c = struct.pack(">I", len(data)) + tag + data
        return c + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)
    with open(path, "wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", S, S, 8, 6, 0, 0, 0))
                + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    with open(os.path.join(out, "radial_bridges_icon.svg"), "w", encoding="utf-8") as fh:
        fh.write(svg())
    png(os.path.join(out, "radial_bridges_icon.png"))
    print("ok")
