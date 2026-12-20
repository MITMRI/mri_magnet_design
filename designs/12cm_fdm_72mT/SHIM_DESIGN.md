# How to make a shim design (12cm_fdm_72mT, one pass)

This takes you from a field map of the built magnet to a list of shim cubes: which ring each cube goes in, where it
sits around the ring, which way it points. Each run takes ~5 min on 12 cores. The method and the results on simulated
builds are in [README.md](README.md#passive-shim-one-pass-74-cubes-build-target).

## What you need

- The repo's Python environment: `.venv/bin/python` (numpy, pandas, magpylib, numba, gurobipy, matplotlib).
- A Gurobi licence on this machine (the academic WLS licence works).
- The design: [`placements.csv`](placements.csv). The tool reads the plate positions from it to place the shim rings.
- A field map of the built magnet (next section).

## 1. Map the field

**Frame:** the magnet's own frame, the same as `placements.csv`.

- Origin at the magnet centre.
- **z** along the bore axis.
- **x** along B0.
- y completes a right-handed frame.

Ring 0 is at the most negative z.

**Points:** points on the surface of the 120 mm DSV (radius 60 mm), spread evenly. Use 1,000-2,000 points; the tool
searches on up to 2,000 of them and checks on all of them. To write an even set of probe positions:

```
.venv/bin/python -c "import sys; sys.path.insert(0, 'utilities'); import shim_12cm as sh, pandas as pd; \
P = sh.sphere_points(1500, 60); pd.DataFrame(dict(x=P[:, 0], y=P[:, 1], z=P[:, 2])).round(3).to_csv('map_points.csv', index=False)"
```

**File:** csv with columns `x, y, z` (mm) and `Bx` (mT). Only the size of Bx is used, so its sign does not matter. Put
the measured value at the point where it was actually measured: the tool uses the x, y, z in the file, not the planned
grid.

**Accuracy:** ~20 ppm, i.e. 1.5 uT at 72 mT, point to point. Error in the map goes straight into the shim. Probe
temperature drift alone can exceed that, so re-measure one reference point every few dozen points and correct for the
drift. The shim is designed on the peak-to-peak over the map, so a single bad point costs as much as a real hot spot.
Re-measure any point that stands out from its neighbours.

## 2. Run the design

```
.venv/bin/python utilities/shim_one_pass_12cm.py designs/12cm_fdm_72mT/placements.csv --map map.csv --cap 74 --out shim
```

What it does: the 1/8" cubes, then 1/16" cubes on top, then all cubes refined together. It optimizes the field as it
will be *with* the cubes' own errors (+-3% Br, +-1.5 deg, +-0.1 mm), not the field of perfect cubes. Then it checks the
layout against 300 random installations of those errors.

It writes to the `--out` folder (here `shim/`):

| File | Contents |
|---|---|
| `one_pass_map.csv` | the layout (next section) |
| `one_pass_map.log` | each step: ppm after the 1/8" cubes, after the 1/16" cubes, after the refinement; the `RESULT` line |
| `summary.csv` | one row per run: cubes of each size, perfect-cube ppm, robust ppm, **as-built median and p90**, minutes |

How to read the `RESULT` line:

```
RESULT 74 cubes (38 x 1/8", 36 x 1/16"): perfect 297 ppm, band 311, as built 327 median / 350 p90 (300 installations)
```

`as built` is the number that matters: the peak-to-peak over the map after installing these cubes, median and 90th
percentile over 300 random sets of cube errors. `perfect` assumes flawless cubes.

### Options worth changing

| Option | Default | Use |
|---|---|---|
| `--cap` | 74 | Most cubes in all. Fewer cubes give worse ppm (section 3). |
| `--big-cap` | 38 | Most 1/8" cubes. More than ~38 did not help in tests. |
| `--search-seed` | 0 | Seed of the random search; results vary by ~20 ppm between seeds (section 3). |
| `--tag` | none | Suffix on the output names, so runs with different caps or seeds don't overwrite each other. |
| `--search-big`, `--search-time` | 90, 120 s | Search time for the 1/8" and 1/16" cubes. More time helps a little; less gets worse quickly. |
| `--k` | 1.25 | Error sigmas kept on each side of the field in the score. 1.25 tracks the median, ~1.7 the p90. |
| `--error-draws` | 300 | Installations in the final check. |

## 3. Pick the cap and the seed

The fewest cubes that meet the target (we use as-built p90 <= 350 ppm) depends on the magnet. Run a few caps and a
second seed, one after another (don't run them in parallel: each run holds ~2 GB and the machine starts swapping), then
pick the smallest layout that meets the target:

```
for c in 50 60 74; do for s in 0 1; do
  .venv/bin/python utilities/shim_one_pass_12cm.py designs/12cm_fdm_72mT/placements.csv --map map.csv \
      --cap $c --search-seed $s --tag _c${c}s$s --out shim
done; done
cat shim/summary.csv
```

That is six runs, ~30 min. In simulation, build 2 (the worst of six) needed all 74 cubes: 60 cubes gave 391 ppm p90.
The other builds reached 297-327 p90 with 74 cubes.

## 4. Read the layout

`one_pass_map.csv` has one row per cube:

| Column | Meaning |
|---|---|
| `ring` | Shim ring, 0 = most negative z (table below). |
| `z` | Height of the cube centre, mm. |
| `size_mm` | 3.175 = 1/8" (K&J B222), 1.5875 = 1/16" (K&J B111). |
| `phi_deg` | Angle of the cube centre around the bore, from +x towards +y; all centres sit on radius 95 mm. |
| `psi_deg` | Direction of the cube's magnetization (its N pole) in the ring plane, from +x towards +y. The cube lies flat with its faces at psi. |

The stack is 10 rings (OD 195, ID 185 mm), one per magnet plate. Cubes lie in pockets open at each ring's +z face,
with their top face 0.3 mm below it. 4 M2 rods (2.2 mm holes) run through every ring at r 95 mm, at 0/90/180/270 deg.
The tool keeps >= 1.0 mm of resin between neighbouring pockets and >= 0.8 mm to the rod holes at any cube rotation.

| Ring | Spans z (mm) | Height | 1/8" cube centre z | 1/16" cube centre z |
|---|---|---|---|---|
| 0 | -168.7 to -141.2 | 27.5 | -143.04 | -142.24 |
| 1 | -141.2 to -103.2 | 37.9 | -105.14 | -104.34 |
| 2 | -103.2 to -62.2 | 41.0 | -64.09 | -63.29 |
| 3 | -62.2 to -29.2 | 33.0 | -31.09 | -30.29 |
| 4 | -29.2 to 0.0 | 29.2 | -1.89 | -1.09 |
| 5 | 0.0 to 29.2 | 29.2 | 27.31 | 28.11 |
| 6 | 29.2 to 62.2 | 33.0 | 60.31 | 61.11 |
| 7 | 62.2 to 103.2 | 41.0 | 101.36 | 102.16 |
| 8 | 103.2 to 141.2 | 37.9 | 139.26 | 140.06 |
| 9 | 141.2 to 168.7 | 27.5 | 166.81 | 167.61 |

## 5. Draw it

The layout ring by ring at true size, with magnetization arrows and rod holes:

```
.venv/bin/python utilities/plot_one_pass_12cm.py designs/12cm_fdm_72mT/placements.csv shim/one_pass_map.csv \
    --layout-png shim/layout.png
```

Example: [shim_two_pass/layout_b2.png](shim_two_pass/layout_b2.png), simulated build 2.

## Trying it without a magnet

Replace `--map map.csv` with a simulated as-built build: `--build 0|1|2`, plus `--build-seed 2` for three more builds.
Builds 0-2 are the same ones as every other result in the README. For a simulated build the plot script can also draw
the field before and after shimming: add `--build N [--build-seed 2] --field-png field.png`.

## If it does not reach the target

- **Run more seeds and the full 74 cubes.** A second seed costs 5 min.
- **Check the map** for single bad points and drift (section 1).
- **Two passes:** if one pass is not enough, `utilities/shim_two_pass_12cm.py` reaches 245-274 ppm in simulation with
  ~100 cubes. It needs a second map and reprinted rings (README, "Passive shim: two passes"). Its pass 2 takes the
  installed one-pass layout as `--installed shim/one_pass_map.csv` and adds 1/16" cubes, designed from a map taken with
  the first cubes in.
