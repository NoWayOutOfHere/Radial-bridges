"""Tests for orca_radial_bridges_any.py. Run with any Python 3.10+ that has numpy and shapely, or with Orca's
own Python (the script then finds the packages Orca installed for its plugins, on Windows, macOS and Linux):

    python -m unittest discover -s tests -v

Synthetic G-code checks the geometry rules exactly; the real Orca 2.5 slices in tests/gcode check that
everything outside the reworked bridges stays byte-identical and that the printer state stays consistent.
"""
import glob
import math
import os
import re
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import orca_radial_bridges_any as rb  # noqa: E402

WORD = re.compile(r"([A-Z])([-+]?(?:\d+\.?\d*|\.\d+))")


# ------------------------------------------------------------------ synthetic G-code

def circle(cx, cy, r, n=120):
    return [(cx + r * math.cos(2 * math.pi * k / n), cy + r * math.sin(2 * math.pi * k / n)) for k in range(n + 1)]


def ring_gcode(r_in=5.0, r_out=8.0, pitch=0.4, absolute_e=False, cx=100.0, cy=100.0, x_scale=1.0):
    """Layer 1: two solid rings (support inside r_in, outside r_out). Layer 2: walls plus a bridge over the
    annulus r_in..r_out filled with straight horizontal lines like Orca does."""
    e_mm = 0.03
    out = ["; generated test", "; retraction_length = 0.8", "; travel_speed = 200", "; layer_height = 0.2",
           "G90", "M82" if absolute_e else "M83", "G92 E0"]
    e = 0.0
    state = {"x": 0.0, "y": 0.0}

    def ext(x, y):
        nonlocal e
        x = cx + (x - cx) * x_scale
        d = math.hypot(x - state["x"], y - state["y"])
        de = d * e_mm
        e += de
        out.append(f"G1 X{x:.3f} Y{y:.3f} E{(e if absolute_e else de):.5f} F3000")
        state["x"], state["y"] = x, y

    def move(x, y):
        x = cx + (x - cx) * x_scale
        out.append(f"G1 X{x:.3f} Y{y:.3f} F12000")
        state["x"], state["y"] = x, y

    def loops(radii, feature):
        out.append(f"; FEATURE: {feature}")
        out.append("; LINE_WIDTH: 0.42")
        for r in radii:
            pts = circle(cx, cy, r)
            move(*pts[0])
            for p in pts[1:]:
                ext(*p)

    out += ["; CHANGE_LAYER", "; Z_HEIGHT: 0.2", "G1 Z0.2"]
    loops([r_in - 0.2 - 0.4 * k for k in range(int((r_in - 1) / 0.4))], "Inner wall")
    loops([r_out + 0.2 + 0.4 * k for k in range(8)], "Outer wall")
    out += ["; CHANGE_LAYER", "; Z_HEIGHT: 0.4", "G1 Z0.4"]
    loops([r_in - 0.2], "Inner wall")
    loops([r_out + 0.2], "Outer wall")
    out.append("; FEATURE: Bridge")
    out.append("; LINE_WIDTH: 0.4")
    y = cy - r_out + pitch / 2
    flip = False
    first = True
    while y < cy + r_out:
        half_out = math.sqrt(max(r_out ** 2 - (y - cy) ** 2, 0))
        segs = []
        if abs(y - cy) < r_in:
            half_in = math.sqrt(r_in ** 2 - (y - cy) ** 2)
            segs = [(cx - half_out, cx - half_in), (cx + half_in, cx + half_out)]
        else:
            segs = [(cx - half_out, cx + half_out)]
        if flip:
            segs = [(b, a) for a, b in reversed(segs)]
        for a, b in segs:
            if abs(b - a) < 0.3:
                continue
            if first:
                move(a, y)
                first = False
            else:
                move(a, y)
            ext(b, y)
        flip = not flip
        y += pitch
    end_x, end_y = state["x"], state["y"]
    out.append("G1 E-0.8 F1800" if not absolute_e else f"G1 E{e - 0.8:.5f} F1800")
    out.append("; FEATURE: Top surface")
    out.append("G1 X0 Y0 F12000")
    return [line + "\n" for line in out], (end_x, end_y), e


def simulate(lines):
    """Replay G-code: returns list of (x0, y0, x1, y1, de, feature), final E (absolute), per-line state."""
    x = y = 0.0
    e = 0.0
    rel = True
    feature = ""
    moves = []
    for raw in lines:
        line = raw.strip()
        if line.startswith(("; FEATURE:", ";TYPE:")):
            feature = line.split(":", 1)[1].strip()
            continue
        code = line.split(";", 1)[0].strip()
        if not code:
            continue
        head = code.split()[0]
        w = dict(WORD.findall(code[len(head):]))
        if head == "M82":
            rel = False
        elif head == "M83":
            rel = True
        elif head == "G92" and "E" in w:
            e = float(w["E"])
        elif head in ("G0", "G1"):
            for v in w.values():
                assert math.isfinite(float(v)), raw
            nx, ny = float(w.get("X", x)), float(w.get("Y", y))
            de = 0.0
            if "E" in w:
                de = float(w["E"]) if rel else float(w["E"]) - e
                e = e + de if rel else float(w["E"])
            moves.append((x, y, nx, ny, de, feature))
            x, y = nx, ny
    return moves, e


class SyntheticRing(unittest.TestCase):
    def test_bounded_bridge_width_controls_actual_extrusion(self):
        for thick in (False, True):
            with self.subTest(thick=thick):
                height = 0.4 if thick else 0.2
                lines, _, _ = ring_gcode()
                lines[:0] = ["; nozzle_diameter = 0.4\n", f"; thick_bridges = {int(thick)}\n"]
                start = lines.index("; FEATURE: Bridge\n")
                lines.insert(start + 2, f"; LAYER_HEIGHT: {height}\n")
                out, report = rb.process_lines(lines)
                self.assertEqual(report["changed"], 1, report)
                self.assertAlmostEqual(report["blocks"][0]["material_percent"], 100, delta=0.1)
                _, blocks, _ = rb.parse(out, False)
                moves = blocks[0].moves
                self.assertGreater(max(m.width for m in moves) - min(m.width for m in moves), 0.08)

                def area(width):
                    return math.pi * width**2 / 4 if thick else height * (width - height * (1 - math.pi / 4))

                for m in moves:
                    self.assertLessEqual(0.32, m.width)
                    self.assertLessEqual(m.width, 0.6)
                    self.assertAlmostEqual(m.height, m.width if thick else height)
                    length = math.hypot(m.x1 - m.x0, m.y1 - m.y0)
                    if length > 0.15:
                        self.assertAlmostEqual(m.e, 0.03 * length * area(m.width) / area(0.4), delta=0.00015)

    def test_smooth_groove_rims_removes_pitch_scale_zigzags(self):
        def jagged_rim(radius):
            points = []
            for i in range(360):
                angle = math.tau * i / 360
                r = radius + 0.12 * (-1) ** i
                points.append((r * math.cos(angle), r * math.sin(angle)))
            return points

        groove = rb.Polygon(jagged_rim(12), [jagged_rim(10)])
        smooth = rb.smooth_groove_rims(groove, 0.4)
        self.assertIsNotNone(smooth)
        for rim, radius in ((smooth.exterior, 12), (smooth.interiors[0], 10)):
            self.assertLess(max(abs(math.hypot(x, y) - radius) for x, y in rim.coords), 0.04)

    def run_ring(self, **kw):
        lines, end, e_total = ring_gcode(**kw)
        out, report = rb.process_lines(lines)
        return lines, out, report, end, e_total

    def test_ring_becomes_radial(self):
        lines, out, report, _end, _ = self.run_ring()
        self.assertEqual(report["changed"], 1, report)
        info = report["blocks"][0]
        self.assertEqual(info["result"], "replaced")
        moves, _ = simulate(out)
        bridge = [m for m in moves if m[5] == "Bridge" and m[4] > 0 and math.hypot(m[2] - m[0], m[3] - m[1]) > 0.6]
        self.assertGreater(len(bridge), 50)
        off = []
        for x0, y0, x1, y1, _de, _f in bridge:
            dx, dy = x1 - x0, y1 - y0
            mx, my = (x0 + x1) / 2 - 100, (y0 + y1) / 2 - 100
            # angle between the line and the radius through its middle
            off.append(abs(dx * my - dy * mx) / (math.hypot(dx, dy) * math.hypot(mx, my)))
        radial = sum(1 for o in off if o < math.sin(math.radians(12)))
        self.assertGreater(radial / len(off), 0.9, f"only {radial}/{len(off)} radial")

    def test_span_shorter_and_area_covered(self):
        _l, _o, report, _e, _ = self.run_ring()
        info = report["blocks"][0]
        self.assertGreater(info["old_span"], 6.0)          # straight lines run along the ring
        self.assertLessEqual(info["new_span"], 3.3)        # gap is 3 mm wide
        self.assertGreaterEqual(info["coverage"], 97.0)
        self.assertLess(info["max_gap"], 0.45)
        self.assertAlmostEqual(info["material_percent"], 100.0, delta=1.0)

    def test_outside_bridge_unchanged_and_position_restored(self):
        lines, out, _r, end, _ = self.run_ring()
        a = "".join(lines).split("; FEATURE: Bridge")
        b = "".join(out).split("; FEATURE: Bridge")
        self.assertEqual(a[0], b[0])                       # everything before the bridge identical
        tail = "".join(lines).split("; FEATURE: Top surface")[1]
        self.assertTrue("".join(out).split("; FEATURE: Top surface")[1].startswith(tail))
        moves, _ = simulate(out[: out.index("; FEATURE: Top surface\n")])
        x, y = moves[-1][2], moves[-1][3]
        self.assertAlmostEqual(x, end[0], places=3)        # nozzle back where Orca expects it
        self.assertAlmostEqual(y, end[1], places=3)

    def test_relative_e_retractions_balanced(self):
        lines, out, _r, _end, _ = self.run_ring()
        start = out.index("; FEATURE: Bridge\n")
        stop = out.index("; FEATURE: Top surface\n")
        moves, _ = simulate(out[start:stop])
        retracts = [m[4] for m in moves if m[4] < 0]
        primes = [m[4] for m in moves if m[4] > 0 and m[0] == m[2] and m[1] == m[3]]
        # the original retract after the bridge is the only unbalanced one
        self.assertAlmostEqual(sum(retracts) + sum(primes), -0.8, places=4)

    def test_absolute_e_resynchronised(self):
        lines, out, report, _end, e_total = self.run_ring(absolute_e=True)
        self.assertEqual(report["changed"], 1)
        _m, e_orig = simulate(lines)
        _m, e_new = simulate(out)
        self.assertAlmostEqual(e_orig, e_new, places=4)
        self.assertIn("G92 E", "".join(out))

    def test_end_code_mode_does_not_change_bridge_extrusion(self):
        def extruded(lines):
            xy, _ = simulate(lines)
            return sum(e for x0, y0, x1, y1, e, feature in xy
                       if feature == "Bridge" and e > 0 and (x0, y0) != (x1, y1))

        for absolute, end_mode in ((False, "M82"), (True, "M83")):
            with self.subTest(absolute=absolute):
                original, _, _ = ring_gcode(absolute_e=absolute)
                original.append(f"{end_mode} ; custom end G-code\n")
                out, report = rb.process_lines(original)
                self.assertEqual(report["changed"], 1, report)
                self.assertAlmostEqual(extruded(out), extruded(original), delta=0.01)
                self.assertEqual(out[-2], original[-1])

    def test_mode_change_inside_a_bridge_retains_original_moves(self):
        lines, _, _ = ring_gcode()
        index = lines.index("; FEATURE: Bridge\n") + 10
        lines[index:index] = ["M82\n", "M83\n"]
        out, report = rb.process_lines(lines)
        self.assertEqual(out, lines)
        self.assertEqual(report["blocks"][0]["result"], "kept (motion state)")

    def test_floating_counterbore_wall_preserves_original_bridge(self):
        lines, _, _ = ring_gcode()
        inner = lines.index("; FEATURE: Inner wall\n")
        outer = lines.index("; FEATURE: Outer wall\n")
        del lines[inner:outer]  # remove the only actual support at the inner edge
        out, report = rb.process_lines(lines)
        self.assertEqual(out, lines)
        self.assertEqual(report["blocks"][0]["result"], "kept (unsupported wall)")

    def test_native_counterbore_support_preserves_bridge_below_next_wall(self):
        lines, _, _ = ring_gcode()
        inner = lines.index("; FEATURE: Inner wall\n")
        outer = lines.index("; FEATURE: Outer wall\n")
        del lines[inner:outer]
        inner = lines.index("; FEATURE: Inner wall\n")
        outer = lines.index("; FEATURE: Outer wall\n", inner)
        inner_wall = lines[inner:outer]
        del lines[inner:outer]
        lines.extend(["; CHANGE_LAYER\n", "G1 Z0.6\n", *inner_wall])
        for mode in ("partiallybridge", "sacrificiallayer"):
            with self.subTest(mode=mode):
                original = [*lines, f"; counterbore_hole_bridging = {mode}\n"]
                out, report = rb.process_lines(original)
                self.assertEqual(out, original)
                self.assertEqual(report["blocks"][0]["result"], "kept (native counterbore support)")

    def test_second_run_is_a_no_op(self):
        _l, out, _r, _e, _ = self.run_ring()
        again, report = rb.process_lines(out)
        self.assertEqual(again, out)
        self.assertEqual(report.get("skipped"), "already processed")

    def test_extra_bridge_layer_follows_matching_reworked_ring(self):
        lines, _, _ = ring_gcode()
        first = lines.index("; FEATURE: Bridge\n")
        stop = lines.index("; FEATURE: Top surface\n")
        lower = lines[:stop]
        upper = ["; CHANGE_LAYER\n", "G1 Z0.6\n", *lines[first:stop]]

        for mode, upper_object, internal, enabled, expected in (
            ("apply_to_all", "ring", False, False, 2),
            ("external_bridge_only", "ring", False, False, 2),
            ("disabled", "ring", False, False, 1),
            ("internal_bridge_only", "ring", False, False, 1),
            ("apply_to_all", "different object", False, False, 1),
            ("apply_to_all", "ring", True, False, 0),
            ("internal_bridge_only", "ring", True, True, 2),
            ("external_bridge_only", "ring", True, True, 1),
        ):
            with self.subTest(mode=mode, upper_object=upper_object, internal=internal, enabled=enabled):
                original = [*lower[:first], "; printing object ring\n", *lower[first:],
                            "; stop printing object ring\n", *upper[:2],
                            f"; printing object {upper_object}\n", *upper[2:], *lines[stop:],
                            f"; enable_extra_bridge_layer = {mode}\n"]
                if internal:
                    original = [l.replace("; FEATURE: Bridge", "; FEATURE: Internal Bridge") for l in original]
                result, report = rb.process_lines(original, {"include_internal": enabled})
                self.assertEqual(report["changed"], expected, report)
                self.assertEqual(sum(b.get("extra_bridge_layer", False) for b in report["blocks"]), expected == 2)
                if expected == 2:
                    self.assertLess(report["blocks"][1]["old_span"], 3.0)
                    self.assertGreaterEqual(report["blocks"][1]["coverage"], 97.0)
                self.assertEqual(sum(l.startswith("; Radial Bridges:") for l in result), expected)

    def test_five_bridge_layers_with_different_contours(self):
        original, _, _ = ring_gcode()
        stop = original.index("; FEATURE: Top surface\n")
        layers = original[:stop]
        for index, (outer, scale) in enumerate(((7.95, 1.02), (7.85, 1.04), (7.8, 1.01), (7.7, 0.99)), 3):
            contour, _, _ = ring_gcode(r_out=outer, x_scale=scale)
            start = contour.index("; FEATURE: Bridge\n")
            stop_contour = contour.index("; FEATURE: Top surface\n")
            layers.extend(["; CHANGE_LAYER\n", f"G1 Z{index * 0.2:.1f}\n", *contour[start:stop_contour]])
        top = original[stop:]
        lines = [*layers, *top, "; enable_extra_bridge_layer = apply_to_all\n"]
        out, report = rb.process_lines(lines)
        self.assertEqual(report["changed"], 5, report)
        self.assertEqual([b["layer"] for b in report["blocks"]], list(range(2, 7)))
        self.assertEqual([b.get("extra_bridge_layer", False) for b in report["blocks"]], [False] + [True] * 4)
        self.assertEqual(len({b["area"] for b in report["blocks"]}), 5)
        self.assertEqual(out[-4:-2], top)

    def test_disabled(self):
        lines, _end, _e = ring_gcode()
        out, report = rb.process_lines(lines, {"enabled": False})
        self.assertEqual(out, lines)

    def test_short_straight_bridge_kept(self):
        # a 4 mm wide straight slot: Orca's lines already cross it the short way
        out = ["M83", "; CHANGE_LAYER", "; FEATURE: Inner wall", "; LINE_WIDTH: 0.42"]
        out += ["G1 X0 Y0 F9000"] + [f"G1 X{x} Y0 E0.5" for x in (30,)] + ["G1 X0 Y6 F9000", "G1 X30 Y6 E0.5"]
        out += ["; CHANGE_LAYER", "; FEATURE: Bridge", "; LINE_WIDTH: 0.4"]
        x = 0.2
        while x < 30:
            out += [f"G1 X{x:.2f} Y0 F9000", f"G1 X{x:.2f} Y6 E0.18 F3000"]
            x += 0.4
        out += ["; FEATURE: Top surface"]
        lines = [line + "\n" for line in out]
        res, report = rb.process_lines(lines)
        self.assertEqual(res, lines, report)

    def test_settings_validation(self):
        with self.assertRaises(ValueError):
            rb.settings({"max_span_mm": -1})
        with self.assertRaises(ValueError):
            rb.settings({"spacing_percent": 10})
        self.assertEqual(rb.settings({"unknown": 1})["max_span_mm"], 30.0)


# ------------------------------------------------------------------ real Orca 2.5 slices

ORIGS = sorted(glob.glob(os.path.join(HERE, "gcode", "*_orig.gcode")))


@unittest.skipUnless(ORIGS, "no sample G-code in tests/gcode")
class RealSlices(unittest.TestCase):
    results = {}

    # settings per sample (default: the plugin's defaults). The Klipper ring uses a tester's settings.
    OPTIONS = {"hohlring_klipper_orig.gcode": {"max_span_mm": 100, "group_angle_deg": 9, "include_internal": True}}

    @classmethod
    def setUpClass(cls):
        for path in ORIGS:
            with open(path, "rb") as fh:
                lines = fh.read().decode("latin-1").splitlines(keepends=True)
            name = os.path.basename(path)
            out, report = rb.process_lines(lines, cls.OPTIONS.get(name))
            cls.results[name] = (lines, out, report)

    # Supported ring grooves are reworked. The counterbore walls in ringnut have no support below.
    RINGS = {"ringnut_orig.gcode": 1, "hohlring_klipper_orig.gcode": 1}

    def test_every_sample_reworked(self):
        for name, (_l, _o, report) in self.results.items():
            with self.subTest(name):
                if name in self.RINGS:
                    self.assertEqual(report["changed"], self.RINGS[name], report)
                if name == "ringnut_orig.gcode":
                    self.assertEqual(sum(b["result"] == "kept (unsupported wall)" for b in report["blocks"]), 4)
                    self.assertTrue(any(b.get("smoothed_rims") for b in report["blocks"]))
                for b in report["blocks"]:
                    if b["result"] == "replaced":
                        self.assertLess(b["new_span"], b["old_span"])
                        self.assertGreaterEqual(b["coverage"], 97.0)
                        self.assertAlmostEqual(b["material_percent"], 100.0, delta=15.0)

    def test_lines_outside_bridges_identical(self):
        for name, (lines, out, report) in self.results.items():
            with self.subTest(name):
                starts = [b["line"] - 1 for b in report["blocks"] if b["result"] == "replaced"]
                if not starts:
                    self.assertEqual(out, lines)
                    continue
                # all original lines before the first replaced bridge are untouched
                first = min(starts)
                self.assertEqual(out[:first], lines[:first])
                # all layers still there, same order, same tail (config/footer)
                tags = ("; CHANGE_LAYER", ";LAYER_CHANGE")
                self.assertEqual(sum(1 for l in out if l.startswith(tags)), sum(1 for l in lines if l.startswith(tags)))
                self.assertGreater(sum(1 for l in lines if l.startswith(tags)), 0)
                self.assertEqual(out[-60:-1], lines[-59:])

    def test_tags_stay_in_the_file_dialect(self):
        """Non-Bambu G-code uses ;TYPE:/;WIDTH:, Bambu G-code ; FEATURE:/; LINE_WIDTH:. The new bridge
        must use the same, or Orca's G-code viewer shows it as the wrong line type."""
        for name, (lines, out, _r) in self.results.items():
            with self.subTest(name):
                bbl = any(l.startswith("; FEATURE:") for l in lines)
                for tag in (("; FEATURE:", "; LINE_WIDTH:") if not bbl else (";TYPE:", ";WIDTH:")):
                    self.assertEqual(sum(1 for l in out if l.startswith(tag)), sum(1 for l in lines if l.startswith(tag)))

    def test_wide_ring_gets_short_radial_lines(self):
        _l, _o, report = self.results.get("hohlring_klipper_orig.gcode", (None, None, None))
        if report is None:
            self.skipTest("no Klipper sample")
        ring = [b for b in report["blocks"] if b["feature"] == "Bridge"][0]
        self.assertEqual(ring["result"], "replaced")
        self.assertGreater(ring["old_span"], 100)
        self.assertLess(ring["new_span"], 35)
        self.assertLess(ring["max_gap"], 0.6)

    def test_wide_ring_with_default_settings(self):
        """Default longest span is 30 mm; lines a bit longer still count when they halve Orca's span."""
        lines = self.results.get("hohlring_klipper_orig.gcode", (None,))[0]
        if lines is None:
            self.skipTest("no Klipper sample")
        _out, report = rb.process_lines(lines)
        ring = [b for b in report["blocks"] if b["feature"] == "Bridge"][0]
        self.assertEqual(ring["result"], "replaced", ring)

    def test_extrusion_total_close(self):
        for name, (lines, out, _r) in self.results.items():
            with self.subTest(name):
                def printed(moves):  # extrusion on XY moves only (no retract/prime)
                    return sum(m[4] for m in moves if m[4] > 0 and (m[0] != m[2] or m[1] != m[3]))
                pos0 = printed(simulate(lines)[0])
                pos = printed(simulate(out)[0])
                self.assertAlmostEqual(pos / pos0, 1.0, delta=0.02)

    def test_moves_stay_inside_bed(self):
        for name, (_l, out, _r) in self.results.items():
            with self.subTest(name):
                moves, _ = simulate(out)
                for x0, y0, x1, y1, de, f in moves:
                    if de > 0 and f in ("Bridge", "Overhang wall"):
                        self.assertTrue(-1 <= x1 <= 301 and -1 <= y1 <= 301, (x1, y1))


if __name__ == "__main__":
    unittest.main()
