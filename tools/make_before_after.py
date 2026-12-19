"""Side-by-side before/after picture of one bridge layer for the plugin description (numpy only).

    python make_before_after.py <orig.gcode> <processed.gcode> <out.png> <dx> <dy> <half_mm> <before text> <after text>
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import orca_radial_bridges_any as rb  # noqa: E402
from render_layer import COLORS, draw_path, png  # noqa: E402

TEAL, WHITE, MINT = (9, 61, 69), (245, 255, 247), (96, 217, 191)
GLYPHS = {
    "A": "01110100011000111111100011000110001", "B": "11110100011000111110100011000111110",
    "E": "11111100001000011110100001000011111", "F": "11111100001000011110100001000010000",
    "M": "10001110111010110101100011000110001", "N": "10001110011010110011100011000110001",
    "O": "01110100011000110001100011000101110", "P": "11110100011000111110100001000010000",
    "R": "11110100011000111110101001001010001", "S": "01111100001000001110000010000111110",
    "T": "11111001000010000100001000010000100", "L": "10000100001000010000100001000011111",
    "G": "01110100011000010111100011000101110", "I": "01110001000010000100001000010001110",
    "D": "11110100011000110001100011000111110", "C": "01110100011000010000100001000101110",
    "0": "01110100011001110101110011000101110", "1": "00100011000010000100001000010001110",
    "2": "01110100010000100010001000100011111", "3": "11110000010000101110000010000111110",
    "4": "00010001100101010010111110001000010", "5": "11111100001111000001000011000101110",
    "6": "00110010001000011110100011000101110", "7": "11111000010001000100010000100001000",
    "8": "01110100011000101110100011000101110", "9": "01110100011000101111000010001001100",
    ".": "00000000000000000000000000110001100", " ": "0" * 35, "-": "00000000000000011111000000000000000",
}


def text(img, x, y, s, scale, color):
    for ch in s.upper():
        g = GLYPHS.get(ch, GLYPHS[" "])
        for k, bit in enumerate(g):
            if bit == "1":
                cx, cy = x + (k % 5) * scale, y + (k // 5) * scale
                img[cy:cy + scale, cx:cx + scale] = color
        x += 6 * scale
    return x


def panel(path, dx, dy, half, size):
    with open(path, "rb") as fh:
        lines = fh.read().decode("latin-1").splitlines(keepends=True)
    layers, blocks, _ = rb.parse(lines, True)
    layer = [b.layer for b in blocks if b.feature in rb.BRIDGE][0]
    cur, prev = layers[layer], layers[layer - 1]
    pts = np.vstack([p for _, _, p in cur + prev])
    x0, y0 = pts.min(axis=0) - 2
    x1, y1 = pts.max(axis=0) + 2
    mx, my = (x0 + x1) / 2 + dx, (y0 + y1) / 2 + dy
    x0, y0, x1, y1 = mx - half, my - half, mx + half, my + half
    k = size / (2 * half)

    def tf(x, y):
        return (x - x0) * k, size - (y - y0) * k

    def visible(p):
        return p[:, 0].max() >= x0 - 1 and p[:, 0].min() <= x1 + 1 and p[:, 1].max() >= y0 - 1 and p[:, 1].min() <= y1 + 1
    img = np.full((size, size, 3), 34, dtype=np.uint8)
    for _f, w, p in prev:
        if visible(p):
            draw_path(img, p, (64, 66, 72), max(1.0, w * k), tf)
    for f, w, p in cur:
        if visible(p):
            draw_path(img, p, COLORS.get(f, (200, 200, 200)), max(1.0, w * k * 0.8), tf)
    return img


def main(a):
    orig, new, out, dx, dy, half, t_before, t_after = a[1], a[2], a[3], float(a[4]), float(a[5]), float(a[6]), a[7], a[8]
    size, gap, head = 640, 16, 84
    canvas = np.zeros((head + size + gap, 2 * size + 3 * gap, 3), dtype=np.uint8)
    canvas[:] = TEAL
    for i, (path, label, color) in enumerate(((orig, t_before, WHITE), (new, t_after, MINT))):
        x = gap + i * (size + gap)
        canvas[head:head + size, x:x + size] = panel(path, dx, dy, half, size)
        text(canvas, x + 4, 22, label, 5, color)
    png(out, canvas)
    print(out)


if __name__ == "__main__":
    main(sys.argv)
