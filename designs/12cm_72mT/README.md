# 12cm_72mT: final design, 72 mT, fewest magnets, as-built robust, 333.8 mm long

The final magnet for the 12 cm imaging sphere: 200 mm bore and 325 mm OD like [12cm_bore200](../12cm_bore200/README.md)
and [12cm_bore200_84mT](../12cm_bore200_84mT/README.md), designed for **72 mT with, in priority order, the fewest
magnets, then the best as-built homogeneity (block errors +-1.5 deg, +-3% Br, +-0.1 mm), then the shortest length**.

| | |
|---|---|
| B0 | **72.18 mT** (Br = 1.30 T; scales linearly with Br) |
| Homogeneity (ideal magnets) | **48.1 ppm** peak-to-peak of Bx over the 120 mm sphere (20,000 surface points) |
| As built, unshimmed | **4,123 ppm median, 5,641 p90** (2,000 Monte Carlo builds, +-1.5 deg / +-3% Br / +-0.1 mm) |
| As built, shimmed | **266-334 ppm median** (worst p90 368) over 3 simulated builds with 44-68 shim cubes (below) |
| Main magnets | **702** x K&J **BX088SH** (N42SH, 1" x 1/2" x 1/2" = 25.4 x 12.7 x 12.7 mm, magnetized through a 1/2" face) |
| Shim magnets | 44-68 per shim (buy ~100) x K&J **B222** (N42 1/8" cube, 3.175 mm) |
| Magnet mass | **21.6 kg** (main blocks; shim cubes add ~10-17 g) |
| Magnet cost | ~**$7,850** for 702 BX088SH at K&J's 500-999 price (~$11.18 each, Nov 2026; check before ordering) + ~$22 for 100 B222 |
| Bore ID (plastic) | **201.1 mm** (2 mm wall); shim insert (rings r 94-99 mm) leaves a 188 mm clear bore |
| OD (plastic) | **325.0 mm** (2 mm wall) |
| Magnet length | **333.8 mm** end to end (12.0 mm shorter than the 84 mT design, 24 mm shorter than the 96 mT one) |
| Plates | **9** (slices at z = 0, +-34.2, +-76.2, +-124.2, +-154.2 mm) |
| Min gaps | 2.41 mm within a ring, 2.08 mm between rings of a slice, 4.60 mm between slices; no overlaps ([gap_check.txt](gap_check.txt)) |

Compared with the 84 mT design: 156 fewer magnets (-18%), 4.8 kg lighter, ~$1,700 cheaper, 12 mm shorter, 2 fewer
plates (9 vs 11), and the halves push apart with 529 N (the 96 mT design: 1,752 N).

## Layout (rings: n blocks @ radius of block centers, mm)

| Slice z | Inner | Middle | Outer |
|---|---|---|---|
| 0 (center) | | 20 @ 131.5 | 40 @ 151.5 |
| +-34.2 | | 23 @ 131.5 | 47 @ 151.5 |
| +-76.2 | | 41 @ 131.5 | 45 @ 151.5 |
| +-124.2 | | 22 @ 126.5 | 28 @ 146.5 |
| +-154.2 | 34 @ 111.5 | 34 @ 131.5 | 47 @ 151.5 |

Every block: [placements.csv](placements.csv) (x, y, z of the block center in mm; rot_z_deg = magnetization angle from
+x; block length along z). Specs and the optimizer's settings: [design.json](design.json). Optimizer output:
[run.log](run.log).

## How it was generated

`final_design_12cm.py` (repo root) is a three-stage Gurobi MILP on the same candidate grid as `field_design_12cm.py`
(9 ring radii, 5 mm apart, x 72 slice positions, 2 mm apart; integer magnet count per ring; rings share slices, mirror
symmetric in z; 300 check points on a quarter of the 120 mm sphere surface):

0. **Starting design**: maximize B0 at the ppm cap until any design reaches 72 mT.
1. **Fewest magnets** with B0 >= 72 mT and |Bx - B0| <= (50 - margin)/2 ppm of B0 at every check point.
   Result: **702, proven optimal** (Gurobi gap 0%).
2. **Best as-built homogeneity** at that magnet count. Each block's errors are independent, so the expected
   mean-square of the as-built field error over the sphere is a *sum over blocks* of per-block terms
   (Br error x its own field shape, tilt x the field of the cross-magnetization, position error x the field gradient).
   That makes it linear in the ring magnet counts, so the MILP can minimize it directly. Result: 948 ppm rms predicted
   (within 0.5% of the proven best). The Monte Carlo (`utilities/tolerance_12cm.py`) agrees to ~6% (894 ppm median rms) and puts the
   peak-to-peak at ~4.4x the rms.
3. **Shortest length** at that count and as-built error (within 2%). Result: 333.8 mm, proven optimal.

Then a check of the exact field on 20,000 points (48.1 ppm), and the 2,000-build Monte Carlo.

```bash
python final_design_12cm.py results/12cm/final_pre/L335_m1_s0.xlsx --b0 72 --max-length 335 --margin 1 \
    --sensors 1200 --slack-count 0 --t-start 300 --t-count 7200 --t-var 5400 --t-len 1800 --jobs 8 --threads 8
```

Defaults used: 200 mm bore, 2 mm bore and OD walls, 325 mm OD, 3 mm between slices, 2 mm between rings, 1.5 mm in a
ring, ripple 5e-7, 50 ppm, tolerances +-1.5 deg / +-3% / +-0.1 mm. It ran in ~17 min on 8 cores (MIT ORCD Engaging,
mit_preemptable); stages stop early once proven optimal.

### The sweep that chose it

`utilities/engaging/sweep.sh` (Slurm array, MIT ORCD Engaging) ran the optimizer for length cap 345 / 340 / 335 mm x
ppm margin 1 / 2 x magnet-count slack 0 / 2%, then the Monte Carlo on each result
(`utilities/engaging/collect.py` -> [sweep_summary.txt](sweep_summary.txt)):

| Magnets | B0 | Ideal ppm | As-built rms (model) | As-built median / p90 (MC) | Length | Settings |
|---|---|---|---|---|---|---|
| 697 | 72.62 | **52.2** (polished: 50.0-50.3) | 968 | 4,250 / 5,787 | 337.8 | 340-345 mm, margin 1 |
| **702** | **72.18** | **48.1** | **948** | **4,123 / 5,641** | **333.8** | 335 mm margin 1; also 340/345 mm margin 1 with 2% slack |
| 718 | 72.65 | 46.9 | 938 | 4,087 / 5,506 | 341.8 | 345 mm, margin 2 |
| 725 | 72.55 | 46.8 | 938 | 4,074 / 5,609 | 337.8 | 340 mm, margin 2 |
| none | | | | | | 335 mm margin 2 (max 71.1 mT); 325 mm (infeasible) |

- **697 is the true minimum** but its exact field is 52.2 ppm (ring ripple the linear model misses);
  `utilities/polish_ppm.py` only gets it to 50.0-50.3 ppm. 702 meets 50 ppm with margin, is 4 mm shorter and 3% more
  robust, for 5 more magnets (~$56). Chosen: 702.
- With 2% count slack, stage 2 picks this same 702-magnet design from the 340 and 345 mm caps too: it is the most
  robust design within 2% of the minimum count. A few more magnets buy little: 718-725 magnets are only ~1% better as
  built.
- **The ppm margin matters more than length here.** At 345 mm, holding back 3 ppm (designing to 47 ppm) gives at most
  70.96 mT (proven), 2 ppm gives > 75 mT. The 50 ppm cap is what limits B0 at these lengths, so 72 mT needs >= ~334 mm.

## 3D views

`python utilities/plot_design_3d.py designs/12cm_72mT/placements.csv`. Red = north side of each block.

| Isometric | Cutaway (y > 0 half) |
|---|---|
| ![iso](magnets_iso.png) | ![cutaway](magnets_cutaway.png) |
| **End (along the bore)** | **Side** |
| ![end](magnets_end.png) | ![side](magnets_side.png) |

Plate with the most blocks (z = +-154.2, 115 blocks), `utilities/plot_slice_2d.py`:

![slice](slice_z+154.2.png)

## As-built tolerance (unshimmed)

`python utilities/tolerance_12cm.py designs/12cm_72mT/placements.csv --pos-tol 0.1 --rms`, 2,000 random builds per
case, ppm peak-to-peak over the 120 mm sphere surface (ideal 48.1). Full table:
[tolerance_pos0.1.txt](tolerance_pos0.1.txt).

| Errors (uniform within) | median ppm | p90 ppm |
|---|---|---|
| position +-0.1 mm | 524 | 692 |
| + Br +-1.5% | 1,689 | 2,327 |
| + angle +-1 deg | 1,753 | 2,391 |
| all: 0.1 mm, 1 deg, 0.5% | 1,839 | 2,467 |
| **all: 0.1 mm, 1.5 deg, 3% (K&J spec)** | **4,123** | **5,641** |
| all: 0.1 mm, 3 deg, 1.5% | 5,311 | 7,173 |

## Forces and assembly

`utilities/forces_12cm.py` ([forces.txt](forces.txt), per-block [forces.csv](forces.csv)),
`utilities/assembly_12cm.py` ([assembly.txt](assembly.txt)), `utilities/insertion_12cm.py`
([insertion.txt](insertion.txt)). Br 1.3 T, ideal blocks.

- The two halves **push apart with 529 N (54 kgf)**; clamp with non-magnetic (316 / brass) tie rods through stiff
  end plates.
- Per block: max force 37.0 N (radial 36.5, tangential 30, axial 13.4 N), max torque 0.83 N m.
- Per slice, axial load the holder carries (outboard stack): at most 529 N, at the +-34.2 plates.
- Stacking plate by plate: 15-43 kgf per plate, 54 kgf to join two halves. On long rods (frictionless): rods
  >= ~1 m keep the end-nut force under 2 kgf at the start of closing; 529 N total (88 N per rod, 6 rods) when closed.
- Worst axial force on one block at any assembly step: 15.6 N; in the finished magnet 13.4 N.
- Filling a plate: a seated block is pulled toward the open face by up to 12.8 N while a neighbour is half inserted;
  the inserted block is sucked in by up to 31 N. Light friction fit or hold-down plate while filling.

## Passive shim insert (K&J B222 1/8" cubes)

`utilities/shim_12cm.py designs/12cm_72mT/placements.csv --targets 100 50` (folder [shim_3.175mm/](shim_3.175mm));
pictures from `utilities/plot_shim_12cm.py`. A stack of 9 printed rings, one per main plate
([rings.csv](shim_3.175mm/rings.csv), heights 27.7-45 mm), **5 mm wall: ring OD 198 / ID 188 mm**, cube centres
midway at r = 96.5 mm (0.25 mm of resin at the ID/OD when a cube sits at 45 deg). **4 M2 rods** run through the
stack at r = 96.5 mm, 0/90/180/270 deg (0 = +x = B0; 2.2 mm holes): no cube centre within 4.15 mm (2.46 deg) of a rod,
which leaves >= 0.8 mm of resin between a hole and a cube at any rotation ([stack.json](shim_3.175mm/stack.json)).
Rods at 45/135/225/315 deg were also tried: 325 / 322 / 306 ppm median, worse on two of the three builds. Cubes lie flat in pockets at each ring's +z face, any angle around the ring and any
magnetization angle in the ring plane. The rings need keys to fix their rotation, and are reprinted for each shim
solution. Same method and error model as the [96 mT design's shim](../12cm_bore200/README.md#passive-shim-insert).

Simulated as-built builds (blocks +-3% Br, +-1.5 deg, +-0.1 mm); cubes with their own +-3% / +-1.5 deg / +-0.1 mm
errors, one installation (median / p90 over 300 installations); peak-to-peak Bx over the 120 mm DSV:

| Build | Unshimmed | Target 100 ppm: cubes, as built | Target 50 ppm: cubes, as built |
|---|---|---|---|
| 0 | 4,398 | 33, 366 / 389 | 44, **334 / 368** |
| 1 | 3,440 | 35, 412 / 438 | 53, **273 / 301** |
| 2 | 3,312 | 41, 470 / 500 | 68, **266 / 302** |

(Before the rods and the 94-99 mm wall, with any angle allowed: 316 / 253 / 236 ppm median at 50 ppm.)
Use the 50 ppm target layout: 44-68 cubes per shim (buy ~100, ~$22). Cubes land in rings 0-6 (mostly 1-6); rings 7-8
stay empty in these builds. Loads are tiny: at most 0.70 N and 3.6 N mm on a cube, < 0.7 N net on the stack, < 3.4 N
while sliding it in; reverse field on a cube at most 126 kA/m vs >= 955 kA/m coercivity. For the real magnet, shim
from a measured map: `--map map.csv` (x, y, z mm, Bx mT; ~500-1,000 points on the DSV surface).

Build 0 (the worst unshimmed), real cubes, one installation:

![field on a cylinder in the DSV](shim_3.175mm/field_cylinder_b0.png)
![central planes](shim_3.175mm/field_planes_b0.png)
![shim cubes](shim_3.175mm/shim_layout_b0.png)

## Not done yet

- Rod holes: the optimizer reserves none. Check clear spots through all 9 plates before the plate CAD
  (`utilities/ring_plate_cad.py designs/12cm_72mT/placements.csv --z 154.2`).
- Ideal blocks and Br = 1.30 T throughout; K&J N42SH runs ~1.29-1.32 T, so B0 may land at ~71.6-73.3 mT.
