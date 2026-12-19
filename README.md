<p align="center"><img src="images/radial_bridges_icon.png" width="128" alt="Radial Bridges icon"></p>

# Radial Bridges for OrcaSlicer

A slicing-pipeline plugin for **OrcaSlicer 2.5** that shortens bridges over ring grooves, open arcs, oval and rectangular rings, and counterbores.

OrcaSlicer bridges every area with straight parallel lines at one angle per layer. Over a ring-shaped gap, most of those lines end up running *along* the gap instead of across it, giving long, saggy spans. Radial Bridges reads the exported G-code, rebuilds each bridge area and refills it with short passes straight across the gap.

![Wide ring: before and after](images/wide_ring_before_after.png)

*A 32 mm wide ring: Orca's longest free span is 118 mm, after Radial Bridges it is 30 mm.*

## What it does

- **Narrow grooves, arcs and ovals:**
  - Groups of short parallel lines cross the band, each group printed as one continuous snake.
  - When the band has turned too far, the direction rotates over a few lines that touch at one line pitch. Then the next group starts.
  - No filler paths, no gaps.
- **Small circles and wide rings:**
  - Counterbores and bands wider than about a quarter of their radius get an even wheel of radial lines.
  - The flow of each short piece follows the spacing to its neighbours, so the denser inner side and the wider outer side even out.
- **Non-circular shapes:**
  - Square rings, rounded rectangles, oval rings and rings with off-centre holes are evaluated from their real contours.
  - Ring pieces without a hole get their centre from a circle fit.
- **Ring closure:** where a closed ring meets its start, cut-short lines are dropped and the remaining gap is shared evenly with whole lines. Every line starts and ends over material.
- **Several areas and layers:**
  - Each bridge island and each layer is evaluated separately.
  - A ring can be reworked while a straight slot next to it keeps Orca's lines.
  - Extra bridge layers above a reworked bridge are reworked too.
- **Counterbores printed face down:** Orca's *Bridge counterbore hole* support paths (partially bridged and sacrificial layer) are preserved.
- **Safety checks:** every candidate is checked for coverage, gaps and longest free span, and the material per bridge is matched to Orca's. If a check fails, Orca's lines stay unchanged.
- **Any printer:** works with Bambu Lab G-code and with the G-code Orca writes for Klipper, Creality, Prusa and others. The new bridge keeps the file's own tag style, so Orca's G-code viewer shows it correctly.

## Install

1. Download [`orca_radial_bridges_any.py`](orca_radial_bridges_any.py).
2. In OrcaSlicer open the **Plugins** dialog and choose **Install local plugin**. Pick the file, then enable **Radial Bridges**.
3. Add it to your process:
   - run the command **Radial Bridges - Add to process**, or
   - pick **Radial Bridges** under **Slicing Pipeline Plugin** in the process settings.
4. Save the process preset.

OrcaSlicer installs the dependencies (NumPy, Shapely) itself.

**Preview:**
- On **Bambu Lab printers**, OrcaSlicer runs pipeline plugins right after slicing, so the preview shows the new lines.
- On **all other printers**, plugins run only when the G-code is exported or sent to the printer. The preview keeps showing Orca's lines, but the printed file has the new ones. To see them, use **File → Import → Import G-code** on the exported file.

Do not combine with Arc Overhang in the same process: both rewrite bridges.

## Settings

| Setting | Default | Meaning |
|---|---|---|
| Longest free span (mm) | 30 | Bridges that would need longer lines keep Orca's pattern, unless the new lines at least halve Orca's longest span. |
| New group every (degrees) | 12 | Smaller values give lines closer to the shortest crossing and more groups. |
| Line pitch (% of Orca) | 100 | Spacing of the new lines relative to Orca's bridge spacing. |
| Also internal bridges | off | Also rework internal bridges over sparse infill. |

## Command line

The plugin file also works as a post-processing script outside OrcaSlicer, with any Python that has NumPy and Shapely:

```
python orca_radial_bridges_any.py file.gcode [settings.json]
```

## Tests

```
pip install numpy shapely
python -m unittest discover -s tests
```

The tests cover:
- synthetic G-code (radial direction, span, coverage, material, untouched code outside bridges, retractions, absolute and relative E)
- real OrcaSlicer 2.5 slices in `tests/gcode`, both Bambu-style and Klipper-style
- the plugin interface against a stub of OrcaSlicer's `orca` module

The models in `tests/models` are synthetic test parts, and `tools/make_test_models.py` builds some of them. `tools/render_layer.py` and `tools/make_before_after.py` draw a G-code layer as a PNG.

## How it works

1. **Parse.** Find each bridge block (`; FEATURE: Bridge` or `;TYPE:Bridge`) and the paths of the layer below.
2. **Rebuild the area.** Buffer Orca's bridge lines into a region. The support is the previous layer plus this layer's walls.
3. **Find the centre.** Use the hole the region surrounds, or a circle fit for open arcs.
4. **Fill.**
   - Narrow bands: march around the band. Each line is square to the smoothed centre line and one pitch from the previous line. When the deviation exceeds half the group angle, turn gradually: each step is at most `asin(0.33·pitch/length)`, so no wedge between two lines gets wider than a third of a line.
   - Small circles and wide bands: an even spoke wheel.
5. **Check.** Measure coverage and the largest interior gap by sampling, measure the longest free run of each line over the support, and compare with Orca's lines.
6. **Write.** Split the lines into pieces of about 1 mm with flow from the neighbour spacing, write them as one snake, match the extrusion to Orca's, and restore the nozzle position and E state at the end of the block.

## Licence and credits

GPL-3.0-or-later, see [LICENSE](LICENSE). This licence is compatible with OrcaSlicer's AGPL-3.0, so the code and ideas can be used in OrcaSlicer itself.

