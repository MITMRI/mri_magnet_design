# 12cm_fdm_72mT: final design for FDM plates, 72 mT, 668 magnets, 337.4 mm long

[12cm_72mT](../12cm_72mT/README.md) redone for **FDM-printed plates on a Bambu H2S** (320 x 340 mm bed) and a shim
insert that lies flat on a **Form 4L** (196 mm bed width): holder OD 325 -> **319 mm**, holder ID 201.1 -> **198.0 mm**,
shim ring OD/ID 198/188 -> **195/185 mm**, every wall between magnets **1.6 mm** (was 2 mm between rings and at the
bore/OD, 1.5 mm in a ring). Same objectives in the same order: 72 mT, then the **fewest magnets**, then the **best
as-built homogeneity** (block errors +-1.5 deg, +-3% Br, +-0.1 mm), then the **shortest length**.

**The homogeneity cap had to move from 50 to 56 ppm.** In the smaller envelope, 72 mT within 50 ppm is impossible
(proven: at most 59.1 mT; section below). 72 mT needs at least 55.1 ppm (proven bound), so the cap is 56 ppm.

| | this design | 12cm_72mT (previous) |
|---|---|---|
| B0 | **72.00 mT** (Br = 1.30 T; scales linearly with Br) | 72.18 mT |
| Homogeneity (ideal magnets) | **55.7 ppm** p-p of Bx, 120 mm sphere (20,000 points) | 48.1 ppm |
| As built, unshimmed (2,000 builds) | **4,397 ppm median, 5,856 p90** | 4,123 / 5,641 |
| As built, shimmed | **one pass, 74 cubes (38 K&J B222 1/8" + 36 B111 1/16"): 273-327 ppm median, p90 297-350**, 6 builds; two passes (~100 cubes, re-map between): 245-274 median; best homogeneity: 72-76 ppm with 312-344 1/16" cubes alone | 266-334 (1/8" cubes, sparser check) |
| Main magnets | **668** x K&J **BX088SH** (N42SH, 25.4 x 12.7 x 12.7 mm, magnetized through a 1/2" face) | 702 |
| Magnet mass | **20.5 kg** | 21.6 kg |
| Magnet cost | ~**$7,470** (668 x ~$11.18, K&J 500-999 price, Nov 2026) | ~$7,850 |
| Holder ID / OD (plastic) | **198.0 / 319.0 mm** (1.6 mm walls) | 201.1 / 325.0 mm |
| Shim insert | rings **OD 195 / ID 185 mm**, cube centres r 95 mm, 185 mm clear bore (1/16"-only option: 195 / 189.5, r 96.1) | 198 / 188, r 96.5 |
| Magnet length | **337.4 mm** | 333.8 mm |
| Plates | **10** (z = +-14.2, +-44.2, +-80.2, +-126.3, +-156.0 mm; no plate at z = 0) | 9 |
| Min gaps | 2.02 mm in a ring, 1.98 mm between rings of a plate, 3.00 mm between plates ([gap_check.txt](gap_check.txt)) | 2.41 / 2.08 / 4.60 |
| Halves push apart with | **1,102 N** (112 kgf) | 529 N |

34 fewer magnets than 12cm_72mT; the price is 7.6 ppm of ideal homogeneity, 4-7% worse as-built spread before
shimming, 3.6 mm more length, one more plate and twice the force between the halves.

## Layout (rings: n blocks @ radius of block centres, mm)

| Plate z | Inner | Middle | Outer | Blocks per plate |
|---|---|---|---|---|
| +-14.20 | | 43 @ 136.69 | | 43 |
| +-44.16 | | 20 @ 129.36 | 45 @ 148.92 | 65 |
| +-80.16 | | 22 @ 121.88 | 46 @ 148.92 | 68 |
| +-126.32 | | 22 @ 127.03 | 45 @ 146.67 | 67 |
| +-156.00 | 35 @ 109.58 | 36 @ 129.20 | 20 @ 148.92 | 91 |

Every block: [placements.csv](placements.csv) (x, y, z of the block centre in mm; rot_z_deg = magnetization angle
from +x; block length along z). **Build from placements.csv, not from rounded radii**: rounding the ring radii to
0.01 mm costs ~10 ppm of ideal homogeneity on this design (the +-14.2 ring alone moves it 56 -> 67 ppm for 0.003 mm);
the as-built spread is hundreds of times larger, so this only matters for reproducing the 55.7 ppm number.
Specs and optimizer settings: [design.json](design.json) (radii to 0.1 um). Optimizer output: [run.log](run.log).

The two middle plates (+-14.2) are 3 mm apart and hold one 43-block ring each; they could be printed as one part with
a 3 mm web if the printer and the pocket retention allow it (see forces).

## Why not 50 ppm

The envelope shrinks the outer ring radius by 3 mm (rmax 151.5 -> 148.9) and moves the inner rings in by 1.5 mm, so
every ring is closer to the 120 mm sphere. The residual that limits homogeneity in these designs is the (4,4)
spherical harmonic (cos 4 phi): each block's contribution to it has the same sign at every field-carrying position, so
it cannot be cancelled by placement, only diluted by putting magnets farther out, and it grows ~ (r_sphere / r_ring)^4.
The previous design spent ~24 of its 25 ppm half-band on it; here it is ~28 ppm. Proven with Gurobi on this grid
(not a solver tolerance artefact: the same bounds come out of a re-scaled formulation and NumericFocus 3):

- max B0 within 50 ppm (margin 1): **59.1 mT** at 345 mm (59.1 at 360, 59.7 at 380 mm: length does not help);
- min ppm at 72 mT: **55.1 ppm** bound (55.2 found), 345 mm cap; 62 mT -> 50.4 ppm, 65 mT -> 52.4 ppm.

Checked as well: the previous 702-block layout shifted 1.5 mm inward gives 979 ppm, and its ring topology on the new
grid is infeasible even with continuous magnet counts. 50 ppm at 72 mT needs about the old envelope; a 323 / 199 mm
holder reaches >= 81.9 mT within 50 ppm, 321 / 198.5 mm ~64 mT.

## How it was generated

`final_design_12cm.py` (repo root), the same three-stage Gurobi MILP as 12cm_72mT, on a finer radial grid
(17 radii 2.455 mm apart, anchored at the OD, x 74 z positions 2 mm apart; 300 check points on a quarter sphere):

```bash
python final_design_12cm.py results/12cm_fdm/L345_p56_m0.5_g2.455.xlsx --b0 72 --b0-max 72.5 --ppm 56 --margin 0.5 \
    --max-length 345 --max-od 319 --bore 198 --bore-wall 1.6 --od-wall 1.6 --layer-wall 1.6 --ring-wall 1.6 \
    --dr-grid 2.455 --sensors 1200 --slack-count 0 --t-start 300 --t-count 7200 --t-var 5400 --t-len 1800 \
    --jobs 6 --threads 6
python utilities/polish_slp_12cm.py results/12cm_fdm/L345_p56_m0.5_g2.455.json \
    results/12cm_fdm/L345_p56_m0.5_g2.455_placements.csv --iters 40 --out designs/12cm_fdm_72mT/placements.csv
```

0. Starting design: max B0 at the ppm cap (72.43 mT, bound 72.50).
1. **Fewest magnets: 668, proven optimal** (gap 0%).
2. Best as-built homogeneity at 668: 1,007 ppm rms predicted (within 0.3% of the proven best); the Monte Carlo
   gives 937 ppm median rms.
3. Shortest length at that count and as-built error: 337.8 mm, proven optimal.
4. Exact field: 72.03 mT / 56.24 ppm (the 300 MILP points miss the worst spots by ~0.7 ppm). The built-in SLSQP
   polish stalls on this design; the new **sequential-LP polish** (`utilities/polish_slp_12cm.py`: exact
   finite-difference Jacobian, minimax LP over the 20,000 check points, trust region) moves z by <= 0.18 mm and radii
   by <= 0.22 mm: **72.00 mT / 55.72 ppm**, 337.4 mm. Allowing it the full 345 mm length gives the same result.

Runs that lost: the 4.91 mm grid (9 radii) gives 683 magnets at 58.7 ppm exact; margin 1 (design to 55 ppm) is below
the 55.1 ppm floor and finds nothing; capping B0 at 72.25 mT also finds nothing (the 72 mT designs sit at 72.3-72.4
before stage 1). Logs: `results/12cm_fdm/` (not in git).

## 3D views

`python utilities/plot_design_3d.py designs/12cm_fdm_72mT/placements.csv`. Red = north side of each block.

| Isometric | Cutaway (y > 0 half) |
|---|---|
| ![iso](magnets_iso.png) | ![cutaway](magnets_cutaway.png) |
| **End (along the bore)** | **Side** |
| ![end](magnets_end.png) | ![side](magnets_side.png) |

Plate with the most blocks (z = +-156.0, 91 blocks), `utilities/plot_slice_2d.py ... --id 198.0 --od 319 --bore 198`:

![slice](slice_z+156.png)

## As-built tolerance (unshimmed)

`python utilities/tolerance_12cm.py designs/12cm_fdm_72mT/placements.csv --pos-tol 0.1 --rms`, 2,000 random builds
per case, ppm peak-to-peak over the 120 mm sphere surface (ideal 55.7). Full table:
[tolerance_pos0.1.txt](tolerance_pos0.1.txt). The linear model matches exact magpylib builds to < 0.3%.

| Errors (uniform within) | median ppm | p90 ppm | 12cm_72mT median / p90 |
|---|---|---|---|
| position +-0.1 mm | 565 | 745 | 524 / 692 |
| + Br +-1.5% | 1,833 | 2,508 | 1,689 / 2,327 |
| + angle +-1 deg | 1,870 | 2,483 | 1,753 / 2,391 |
| all: 0.1 mm, 1 deg, 0.5% | 1,951 | 2,602 | 1,839 / 2,467 |
| **all: 0.1 mm, 1.5 deg, 3% (K&J spec)** | **4,397** | **5,856** | 4,123 / 5,641 |
| all: 0.1 mm, 3 deg, 1.5% | 5,621 | 7,528 | 5,311 / 7,173 |

B0 spread (K&J spec): 0.066 mT sd.

## Systematic print errors (new)

The Monte Carlo draws every block's error independently. A printed holder also errs *together*: FDM shrinkage
scales a whole plate, a plate's pocket ring can come out a little large, a stack of plates can be long or short.
`python utilities/systematic_12cm.py designs/12cm_fdm_72mT/placements.csv` ([systematic.txt](systematic.txt)),
exact field, ideal blocks:

| Error | ppm | B0 |
|---|---|---|
| every plate scaled -0.2% / +0.2% (0.28 mm at r 140) | 117 / 101 | +0.42% / -0.42% |
| every plate scaled -0.5% / +0.5% | 245 / 216 | +1.06% / -1.05% |
| every ring radius -0.1 / +0.1 mm | 95 / 83 | |
| one ring's radius +-0.1 mm (both mirrored plates) | 63-795 (worst: the 43-block ring at +-14.2) | |
| one plate pair 0.1 mm out / in | 140-713 (worst: +-44.2) | |
| plate stack 0.3% short / long | 141 / 157 | |

12cm_72mT is about the same (one ring +-0.1 mm: 93-415 ppm; one plate pair: 122-779 ppm). All of these are
small next to the 4,400 ppm random spread, and the shim removes them with the rest; uncompensated shrinkage mostly
moves B0 (~0.2% per 0.1% of scale). Compensate the known shrinkage of the filament in the slicer, and keep the
+-14.2 rings and the +-44.2 plate spacing accurate (spacers or a stiff stack) if a printer has to be picked over
another.

## Forces and assembly

`utilities/forces_12cm.py` ([forces.txt](forces.txt), per-block [forces.csv](forces.csv)),
`utilities/assembly_12cm.py` ([assembly.txt](assembly.txt)), `utilities/insertion_12cm.py`
([insertion.txt](insertion.txt)). Br 1.3 T, ideal blocks.

- **The two halves push apart with 1,102 N (112 kgf)**, twice 12cm_72mT's 529 N: the two 43-block rings at +-14.2
  are only 3 mm apart and repel each other with 744 N. Clamp with non-magnetic (316 / brass) tie rods through stiff
  end plates: 184 N per rod with 6 rods when closed.
- Per block: max force 43.4 N (radial 41.9, tangential 29.5, axial 27.8 N), max torque 0.93 N m. The axial maximum
  is in the +-14.2 plates: **every block there is pushed 27.8 N away from the midplane** (vs 13.4 N max before), so
  those pockets need a solid floor on the outboard side (or a retaining plate), not just friction.
- Axial load the holder carries: at most 1,102 N, at the +-14.2 plates (412 N at +-80.2 outboard).
- Stacking plate by plate: 17-34 kgf per plate, 97-112 kgf for the step that brings the two middle plates together.
  On long rods (frictionless): rods >= ~1.2 m keep the end-nut force under 2 kgf at the start of closing; 1.0 m
  rods: 2.2 kgf.
- Worst axial force on one block at any assembly step: 34.6 N (adding the +14.2 plate onto the -14.2 one); in the
  finished magnet 27.8 N.
- Filling a plate: a seated block is pulled toward the open face by up to 13.6 N while a neighbour is half inserted;
  the inserted block is sucked in by up to 30 N. Light friction fit or hold-down plate while filling.

## Passive shim: one pass, 74 cubes (build target)

One map, one set of rings, at most 75 cubes, as-built p90 <= 350 ppm on every build tried.
**Step-by-step: [SHIM_DESIGN.md](SHIM_DESIGN.md)** (map format, running the tool, picking the cap, reading the layout).
[`utilities/shim_one_pass_12cm.py`](../../utilities/shim_one_pass_12cm.py), folder [shim_one_pass/](shim_one_pass):

```
utilities/shim_one_pass_12cm.py designs/12cm_fdm_72mT/placements.csv --map map.csv --cap 74 --out shim
```

(simulated here with `--build N [--build-seed 2]` instead of `--map`). ~5 min on 12 cores: fields from
[`utilities/fastshim.py`](../../utilities/fastshim.py) (numba, magpylib's exact cuboid formula, checked to 1e-11). In a
single pass every cube's own error (+-3% Br, +-1.5 deg, +-0.1 mm) stays in the final field, so the tool optimizes the
as-built spread, not the perfect-cube field: it minimizes the peak-to-peak of B +- 1.25 sigma, where sigma(p) is the
spread the cube errors put on each DSV point. Steps: 1/8" cubes (continuous optimum, rounded, grid search, sequential-LP
refinement), then 1/16" cubes on top (continuous optimum of what is left, grid search), then every cube refined
together; checked on 8,000 points with 300 installations of the cubes' errors.

| Build | Unshimmed | Cubes | Perfect cubes | **As built, median / p90** |
|---|---|---|---|---|
| 0 | 4,396 | 38 + 36 = 74 | 270 | **300 / 319** |
| 1 | 3,214 | 38 + 36 = 74 | 257 | **288 / 304** |
| 2 | 5,697 | 38 + 36 = 74 | 297 | **327 / 350** |
| 0, seed 2 | 5,947 | 38 + 36 = 74 | 238 | **273 / 297** |
| 1, seed 2 | 5,140 | 38 + 36 = 74 | 270 | **303 / 327** |
| 2, seed 2 | 6,292 | 38 + 36 = 74 | 230 | **275 / 303** |

- **Fewer cubes cost ppm:** build 2 with 60 cubes (38 + 22) is 369 / 391. On the real magnet run the tool on the map
  with a few `--cap` values (5 min each) and install the smallest that meets the target; build 2 needs all 74.
- **Rings and clearances:** the 195 / 185 rings below (5 mm wall, SLA, Form 4L), both sizes at r 95 mm in pockets at
  each ring's +z face; all six layouts keep >= 1.0 mm of resin between cubes and >= 0.8 mm to the M2 rod holes.
- **Parts:** 38 B222 + 36 B111; buy ~50 + ~50. Loads as in the two-pass section (same rings and radius).
- **Search luck:** results vary ~20 ppm with `--search-seed`; on the real map, a second seed costs 5 min.
- The map has to be good to ~20 ppm (1.5 uT at 72 mT); map noise is not simulated.

Worst build (2): field unshimmed and shimmed (real cubes, one installation) and the cubes ring by ring at true size:

![field, one-pass shim](shim_two_pass/field_b2.png)
![one-pass layout](shim_two_pass/layout_b2.png)

## Passive shim: two passes, ~100 cubes (alternative: lower ppm, needs a second map)

The fewest cubes that reach < 300 ppm as built, at the cost of a second map and reprinted rings. [`utilities/shim_two_pass_12cm.py`](../../utilities/shim_two_pass_12cm.py),
folder [shim_two_pass/](shim_two_pass):

1. **Pass 1:** 38 K&J B222 1/8" cubes, designed from a map of the bare magnet, take out the bulk (4,400 -> ~350 ppm).
2. Install them and **map again**: the map now holds pass 1's cubes with their real errors.
3. **Pass 2:** K&J B111 1/16" cubes, designed from that map, trim the rest.

```
utilities/shim_two_pass_12cm.py designs/12cm_fdm_72mT/placements.csv --pass 1 --map map0.csv --out shim
utilities/shim_two_pass_12cm.py designs/12cm_fdm_72mT/placements.csv --pass 2 --map map1.csv --installed shim/pass1_map.csv --out shim
```

(simulated here with `--build N [--build-seed 2]` instead of `--map`; pass 1 `--search-time 900`, pass 2 `--target 200
--search-time 300`). Each pass: the least continuous magnet that reaches the target, rounded to whole cubes, a local
search on exact cube fields, sequential-LP refinement (positions and magnetization angles), then each new cube's own
errors (+-3% Br, +-1.5 deg, +-0.1 mm, 300 installations). Peak-to-peak Bx over the 120 mm DSV, 8,000 points:

| Build | Unshimmed | Pass 1: 38 x 1/8", perfect / as built | Pass 2 1/16" cubes | **Cubes in all** | Final, perfect | **Final as built, median / p90** |
|---|---|---|---|---|---|---|
| 0 | 4,396 | 346 / 405 | 66 | **104** | 241 | **253 / 257** |
| 1 | 3,214 | 306 / 364 | 44 | **82** | 238 | **246 / 248** |
| 2 | 5,697 | 322 / 387 | 57 | **95** | 235 | **245 / 250** |
| 0, seed 2 | 5,947 | 406 / 476 | 60 | **98** | 231 | **245 / 251** |
| 1, seed 2 | 5,140 | 467 / 538 | 121 | **159** | 247 | **260 / 265** |
| 2, seed 2 | 6,292 | 357 / 427 | 43 | **81** | 263 | **274 / 279** |

Builds 0-2 are the same as-built builds as every other shim result here; the seed-2 builds are fresh draws, all from
the bad tail (5,100-6,300 ppm against a 4,397 median). Pass 2 was designed on one installation of pass 1 (421, 353, 373,
476, 525 and 403 ppm), so pass 1's cube errors are corrected and only the 1/16" cubes' errors remain (~10 ppm).

- **The count is set by pass 1.** Build 1 seed 2's pass 1 left 525 ppm and pass 2 needed 121 cubes; the others needed
  43-66. Pass 1 is cheap (~25 min): run it with a few `--search-seed` values and install the best.
- **Fewer cubes cost ppm.** On build 0 (prototype runs): 38 + 21 = 59 cubes reach 302 ppm, 38 + 58 = 96 reach 238;
  with 30 big cubes, 30 + 77 reach 290 and 30 + 109 reach 242; with 22, pass 2 needs ~125 for 250 ppm. More than ~38 big
  cubes did not help (46 left 314 ppm, worse than 38's 296).
- **Rings:** the 195 / 185 rings (5 mm wall, SLA, Form 4L), both sizes centred at r 95 mm in pockets at each ring's +z
  face, >= 1.0 mm of resin between cubes and >= 0.8 mm to the M2 rod holes at any rotation (checked on all six layouts).
  Print pass 1's rings with 1/8" pockets; after the second map, reprint them with both pocket sizes and move the 1/8"
  cubes across in their places.
- **Loads:** the same as the 1/8" layouts in [shim_3.175mm/](shim_3.175mm) (same ring and radius): at most 0.66 N and
  2.4 N mm on a 1/8" cube, < 0.1 N on a 1/16" cube, a reverse field of at most 70 kA/m against >= 955 kA/m coercivity,
  < 2 N to slide the stack in.
- **Parts:** 38 B222 + 43-121 B111, ~$15-25. Buy ~50 B222 and ~200 B111.
- **The maps** have to be good to ~20 ppm (1.5 uT at 72 mT) on 1,000-2,000 points of the DSV surface; map noise is not
  simulated. Probe temperature drift alone can exceed that: re-measure a reference point during the map.

(The pictures `shim_two_pass/field_b2.png` and `layout_b2.png` now show the one-pass shim above; the two-pass
layouts are in the pass csv files and `utilities/plot_two_pass_12cm.py` redraws them.)

Also tried for few cubes (build 0 unless noted, as built): **1/8" + 1/16" in one pass**, at most 75 cubes: 290 / 336 / 321
ppm on builds 0-2, and 313-336 with 100-125 (the single pass also keeps every 1/8" cube's error, ~60 ppm);
**1/4" cubes on a ring outside the 319 mm holder (r 166)**: 75 cubes reach 385 ppm. Out there a cube is ~3x farther
from the sphere, so even the continuous optimum needs 46-55 1/4" cubes for 300 ppm (394-476 1/8" cubes), and each 1/4"
cube is still a ~600 ppm step.

## Passive shim insert, best homogeneity (K&J B111 1/16" cubes)

`utilities/shim_12cm.py designs/12cm_fdm_72mT/placements.csv --cube 1.5875 --ring-od 195 --ring-id 189.5 --targets 50
--max-cubes 600 --mass 0.03 --price 0.108` (folder [shim_1.5875mm/](shim_1.5875mm); optimized on 1,000 points of the
DSV surface, checked on 8,000); pictures from `utilities/plot_shim_12cm.py ... --cube 1.5875 --bore 189.5`. A stack of
10 printed rings, one per main plate ([rings.csv](shim_1.5875mm/rings.csv), heights 27.6-41.1 mm), **ring OD 195 /
ID 189.5 mm** (2.75 mm wall; fits flat on the Form 4L's 196 mm bed width), cube centres midway at r = 96.1 mm with
0.25 mm of resin at the ID/OD when a cube sits at 45 deg, 189.5 mm clear bore. Cube centres at least 3.24 mm apart
(1.0 mm of resin between cubes at any rotation), up to 180 per ring. **4 M2 rods** at r = 96.1 mm, 0/90/180/270 deg
([stack.json](shim_1.5875mm/stack.json)). Cubes lie flat in pockets at each ring's +z face, any angle around the ring
and any magnetization angle in the ring plane; rings are reprinted for each shim solution.

Simulated as-built builds (blocks +-3% Br, +-1.5 deg, +-0.1 mm); cubes with their own +-3% / +-1.5 deg / +-0.1 mm
errors, one installation (median / p90 over 300 installations); peak-to-peak Bx over the 120 mm DSV (8,000 points):

| Build | Unshimmed | Cubes | Perfect cubes | **As built** |
|---|---|---|---|---|
| 0 | 4,396 | 344 | 53.5 | **72.0 / 80.0** |
| 1 | 3,214 | 312 | 54.8 | **72.7 / 80.2** |
| 2 | 5,697 | 322 | 57.2 | **76.1 / 85.9** |

312-344 cubes per shim (~10 g): buy ~500 (B111 comes in 10-packs, listed at $1.08 per pack in Dec 2026, so ~$54).
Cubes land in rings 1-7 (up to 89 in one ring); rings 0, 8 and 9 stay empty in these builds. Loads are tiny: at most
0.096 N and 0.5 N mm on a cube, < 0.3 N net on the stack, < 3.1 N while sliding it in; reverse field on a cube at
most 77 kA/m vs >= 955 kA/m coercivity. Each pocket fixes its cube's magnetization angle, but a cube fits a square
pocket 4 ways up and 4 ways around: check every cube's N face against the layout (a marked reference magnet or
compass, non-magnetic tweezers). For the real magnet, shim from a measured map: `--map map.csv` (x, y, z mm, Bx mT;
~500-1,000 points on the DSV surface).

Build 2 (the worst unshimmed), real cubes, one installation:

![field on a cylinder in the DSV](shim_1.5875mm/field_cylinder_b2.png)
![central planes](shim_1.5875mm/field_planes_b2.png)
![shim cubes](shim_1.5875mm/shim_layout_b2.png)

### Why 1/16" cubes (what was tried)

Same three builds, median as built (b0 / b1 / b2):

| Shim | Checked on | Result |
|---|---|---|
| 1/8" B222, ring 195 / 185 (5 mm wall, cubes at r 95), pipeline optimizing on 500 points ([shim_3.175mm/](shim_3.175mm)) | 2,000 pts | 411 / 485 / 503 |
| the same layouts, perfect cubes | 8,000 pts | 381 / 464 / 481 |
| 1/8", 12cm_72mT's ring 198 / 188 (r 96.5; does not fit the Form 4L flat) | 2,000 pts | 346 / 411 / 368 |
| 1/8", greedy whole-cube local search + refinement on dense points, 10 rings | 8,000 pts | 357 / 423 / 502 |
| 1/8", the same with 20 thinner rings (two cube planes per plate) | 8,000 pts | 345 / 413 / 419 |
| **1/16" B111, ring 195 / 189.5 (cubes at r 96.1)** | **8,000 pts** | **72 / 73 / 76** |

A 1/8" cube is ~2,000 ppm at the nearest point of the sphere, so turning the continuous optimum (50 ppm in every
build) into whole cubes cost ~350 ppm, and the cubes' own errors added 50-60 ppm more; no placement method fixed that
(a Gurobi MILP on cube sites found nothing better than its start in 300 s, with a 12 ppm relaxation bound; a second
installation pass with whole cubes moved 333 -> 332 ppm). A 1/16" cube has 1/8 the moment: rounding costs ~5 ppm
(50 -> 53-57), the cube errors add ~19 ppm in total even with 8x as many cubes, and it turns freely in a 2.75 mm wall
instead of 5 mm, so the cubes sit 1.1 mm farther from the sphere than the 1/8" ones would.

The refinement step also fits its optimization points: a 1/8" layout tuned on 500 points read 261 ppm there and
378 ppm on 2,000. `shim_12cm.py` now defaults to 1,000 optimization and 8,000 check points. 12cm_72mT's shim numbers
(266-334 ppm) came from the 500 / 2,000 setup and would read higher on a dense check.

## Assumptions and not done yet

- **Walls**: 1.6 mm everywhere is the minimum plastic between the *blocks*; the tightest block-to-block gaps are
  1.98 mm (rings of one plate) and 2.02 mm (in a ring), so pocket clearance can be at most ~0.19 mm per side there.
  If the FDM pockets need more, the walls get thinner than 1.6 mm at those spots.
- 3 mm between plates (25.4 mm blocks on a 28.4 mm pitch), as before.
- The two-pass shim rings (SLA, Form 4L) have a 5 mm wall (OD 195 / ID 185) with both cube sizes at r 95: 0.25 mm of
  resin outside a 1/8" cube at 45 deg, 1.0 mm between cubes. The 1/16"-only option's rings have a 2.75 mm wall
  (195 / 189.5), with the same 0.25 mm skin. Check that the pocket sizes and these thin skins print cleanly.
- The bed: the 319 mm plates leave 0.5 mm per side on the H2S's 320 mm axis; check the usable area (purge / clips)
  before slicing.
- Rod holes: the optimizer reserves none. Check clear spots through all 10 plates before the plate CAD
  (`utilities/ring_plate_cad.py designs/12cm_fdm_72mT/placements.csv --z 156 --id 198.0 --od 319`).
- Ideal blocks and Br = 1.30 T throughout; K&J N42SH runs ~1.29-1.32 T, so B0 may land at ~71.4-73.1 mT.
