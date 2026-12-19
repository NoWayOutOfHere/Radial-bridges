"""Draw one G-code layer as PNG (top view), coloured like Orca's line types. Needs numpy only.

    python render_layer.py <file.gcode> <out.png> [layer|auto] [--size 900] [--title text] [--crop dx dy half]

'auto' picks the first layer that contains a bridge. The previous layer is drawn in grey underneath.
"""
import math
import os
import struct
import sys
import zlib

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import orca_radial_bridges_any as rb  # noqa: E402

COLORS = {
    "Bridge": (77, 128, 186), "Internal Bridge": (77, 128, 186), "Overhang wall": (255, 140, 20),
    "Outer wall": (255, 200, 60), "Inner wall": (255, 230, 120), "Sparse infill": (176, 48, 41),
    "Internal solid infill": (150, 84, 204), "Top surface": (240, 64, 64), "Gap infill": (255, 255, 255),
    "Bottom surface": (90, 160, 90),
}
FONT = {  # 3x5 pixel font for digits and a few letters
    "0": "111101101101111", "1": "010110010010111", "2": "111001111100111", "3": "111001111001111",
    "4": "101101111001001", "5": "111100111001111", "6": "111100111101111", "7": "111001001001001",
    "8": "111101111101111", "9": "111101111001111", ".": "000000000000010", " ": "000000000000000",
    "-": "000000111000000", ">": "100010001010100", "m": "000000111111101", "%": "101001010100101",
    ":": "000010000010000",
}


def png(path, img):
    h, w, _ = img.shape
    raw = b"".join(b"\0" + img[y].tobytes() for y in range(h))

    def chunk(t, d):
        c = struct.pack(">I", len(d)) + t + d
        return c + struct.pack(">I", zlib.crc32(t + d) & 0xFFFFFFFF)
    with open(path, "wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 2, 0, 0, 0))
                + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))


def draw_path(img, pts, color, width_px, tf):
    h, w, _ = img.shape
    r = max(0.5, width_px / 2)
    for (x0, y0), (x1, y1) in zip(pts[:-1], pts[1:]):
        ax, ay = tf(x0, y0)
        bx, by = tf(x1, y1)
        n = int(max(abs(bx - ax), abs(by - ay)) / max(r * 0.7, 0.5)) + 1
        xs = np.linspace(ax, bx, n + 1)
        ys = np.linspace(ay, by, n + 1)
        ri = int(math.ceil(r))
        for dx in range(-ri, ri + 1):
            for dy in range(-ri, ri + 1):
                if dx * dx + dy * dy <= r * r + 0.25:
                    px = np.clip((xs + dx).astype(int), 0, w - 1)
                    py = np.clip((ys + dy).astype(int), 0, h - 1)
                    img[py, px] = color


def text(img, x, y, s, scale=3, color=(235, 235, 235)):
    for ch in s:
        g = FONT.get(ch, FONT[" "])
        for k, bit in enumerate(g):
            if bit == "1":
                cx, cy = x + (k % 3) * scale, y + (k // 3) * scale
                img[cy:cy + scale, cx:cx + scale] = color
        x += 4 * scale


def main(argv):
    src, out = argv[1], argv[2]
    which = argv[3] if len(argv) > 3 and not argv[3].startswith("--") else "auto"
    size = int(argv[argv.index("--size") + 1]) if "--size" in argv else 900
    label = argv[argv.index("--title") + 1] if "--title" in argv else ""
    with open(src, "rb") as fh:
        lines = fh.read().decode("latin-1").splitlines(keepends=True)
    layers, blocks, _ = rb.parse(lines, True)
    if which == "auto":
        bl = [b.layer for b in blocks if b.feature in rb.BRIDGE]
        layer = bl[0] if bl else len(layers) // 2
    else:
        layer = int(which)
    cur, prev = layers[layer], layers[layer - 1] if layer > 0 else []
    pts_all = np.vstack([p for _, _, p in cur + prev]) if cur or prev else np.zeros((1, 2))
    x0, y0 = pts_all.min(axis=0) - 2
    x1, y1 = pts_all.max(axis=0) + 2
    if "--crop" in argv:  # --crop <cx> <cy> <half size>  in mm, relative to the layer's bounding box centre
        i = argv.index("--crop")
        cx, cy, hs = (float(v) for v in argv[i + 1:i + 4])
        mx, my = (x0 + x1) / 2 + cx, (y0 + y1) / 2 + cy
        x0, y0, x1, y1 = mx - hs, my - hs, mx + hs, my + hs
    span = max(x1 - x0, y1 - y0)
    k = (size - 20) / span

    def tf(x, y):
        return 10 + (x - x0) * k, size - 10 - (y - y0) * k
    img = np.full((size, size, 3), 38, dtype=np.uint8)

    def visible(p):
        m = 1.0
        return (p[:, 0].max() >= x0 - m and p[:, 0].min() <= x1 + m
                and p[:, 1].max() >= y0 - m and p[:, 1].min() <= y1 + m)
    prev = [q for q in prev if visible(q[2])]
    cur = [q for q in cur if visible(q[2])]
    for _f, w, p in prev:
        draw_path(img, p, (70, 70, 74), max(1.0, w * k), tf)
    for f, w, p in cur:
        draw_path(img, p, COLORS.get(f, (200, 200, 200)), max(1.0, w * k * 0.8), tf)
    if label:
        text(img, 12, 12, label)
    png(out, img)
    print(out, "layer", layer)


if __name__ == "__main__":
    main(sys.argv)
