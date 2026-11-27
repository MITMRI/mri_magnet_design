# Utilities

Analysis scripts for a finished design. Each one reads a design's `placements.csv` (written by
`field_design_12cm.py`: one row per 12.7 x 12.7 x 25.4 mm N42SH block, columns `x, y, z, rot_z_deg`; magnetization
along the block's local x, rotated by `rot_z_deg` about the bore axis z). Run them from the repo root:

```
python utilities/<script>.py designs/<design>/placements.csv
```

All of the force scripts integrate the magnetic surface charge on each block's two pole faces (Gauss-Legendre
quadrature) in the exact cuboid fields from magpylib, assuming Br = 1.3 T, ideal blocks and no iron. The heavy ones are
parallelized and chunked to stay at about 4 GB of RAM; `--jobs` sets the number of worker processes.

| Script | What it answers | Writes | Runtime |
|---|---|---|---|
| `plot_design_3d.py` | 3D views of the blocks (iso, end, side, cutaway) | `magnets_*.png` | seconds |
| `check_gaps.py` | Smallest gap between blocks: within a ring, between rings of a slice, between slices | stdout | seconds |
| `tolerance_12cm.py` | Monte Carlo as-built homogeneity for position, magnetization-angle and Br errors | stdout | ~1 min |
| `forces_12cm.py` | Force and torque on every block in the finished magnet; net load per ring and per slice; force between the two halves | `forces.csv` + stdout | ~45 s |
| `assembly_12cm.py` | Force on each plate (and on each block) while stacking the plates in several orders, and while closing all plates together on long rods; rod length needed | `assembly_pairs.pkl` (cache) + stdout | ~4 min first run, seconds after |
| `insertion_12cm.py` | Axial force on seated blocks while a neighbour is pushed into its pocket, and on the block being inserted | stdout | ~1 min |
| `plot_slice_2d.py` | 2D cross-section of one plate (default: the one with the most blocks): block footprints, magnetization, bore, OD, DSV | `slice_z<z>.png` | seconds |
| `plot_shim_12cm.py` | Pictures of a shim solution: Bx on a cylinder inside the DSV (side unrolled, end caps) and central planes before/after (real cubes), the cubes ring by ring | `field_cylinder_b<i>.png`, `field_planes_b<i>.png`, `shim_layout_b<i>.png` | ~1 min |
| `shim_12cm.py` | Passive shim insert (a stack of printed rings in the bore holding 1/8" cubes): placement from a field map or simulated as-built builds, as-built ppm with the cubes' own errors, loads on the cubes and the stack | `shim_<cube>mm/` | ~6 min for 3 builds |
| `polish_ppm.py` | Homogeneity polish of a finished design: nudges slice z and ring radii (counts fixed, never longer) to minimize ideal ppm at B0 >= a floor | `design.json`, `placements.csv` (`--out`) | ~1 min |
| `engaging/sweep.sh` | Slurm array on MIT ORCD Engaging running `final_design_12cm.py` over length cap x ppm margin x magnet-count slack, then `tolerance_12cm.py` on each result | `results/12cm/final/<tag>.*` on the cluster | <= ~4 h per task |
| `engaging/collect.py` | One-line-per-task summary of a sweep (magnets, B0, ppm, as-built rms, Monte Carlo median/p90, length) | stdout | seconds |

Saved outputs live next to the design, e.g. `designs/12cm_bore200/forces.txt`, `assembly.txt`, `insertion.txt`
(stdout redirected), and `designs/12cm_bore200_84mT/tolerance*.txt`.

## Conventions

- `forces_12cm.py`: `Fr`, `Ft`, `Fz` are radial, tangential and axial components (N); `T`/`Tz` torque about the
  block centre (N m). Per-slice "outboard stack" is the axial load a holder must carry at that slice: the sum over it
  and every slice farther from the midplane.
- `assembly_12cm.py`: "push" > 0 means the incoming plate is pushed away from the stack (it must be pressed in). The
  signed per-block table is for building from the -z end; "back" = toward -z (toward the plates already built).
  The long-rod model treats plates as sliding without friction on the rods, with contact between touching plates;
  rod length = extra spread E + magnet span + 60 mm (10 mm end plates, 20 mm nut/washer/spare thread per end).
- `insertion_12cm.py`: pockets have a floor on the outward face (away from the midplane) and are open toward the
  midplane; plates are filled one at a time before stacking. "Pull-out" is force on a seated block toward its open
  face.
- `shim_12cm.py`: continuous optimum (least magnet for a target ppm, Gurobi barrier) -> cubes by walking each ring ->
  SLSQP refinement of every cube's ring angle and magnetization angle with exact fields. `--targets` sets the ppm
  targets tried; the cube count follows from the physics, at most `--max-cubes`. "real" = the cubes' own Br/angle
  errors (default +-3% / +-1.5 deg / +-0.1 mm), one installation; the main blocks get +-0.1 mm too (`--pos-tol`). `--parallel` builds run at once (~1.5-2 GB each).
  One shim ring per main plate (boundaries halfway between plates), cubes at each ring's +z face. Ring wall
  `--ring-od 198 --ring-id 188` (cubes midway); `--rods 4` axial rods (`--rod-d 2.2` holes, `--rod-wall 0.8`,
  `--rod-phase 0` deg) on the cube radius, no cubes there; geometry written to `stack.json` for the plot script.
  `--map map.csv` (x, y, z mm, Bx mT): shim a measured map instead of simulated builds; a few hundred to 1,000 points
  on the DSV surface are enough (Bx is harmonic, so its extremes are on the surface).
- `tolerance_12cm.py`: `--ang-tol` / `--br-tol` add a case at those tolerances (default +-1.5 deg / +-3%, the KJ spec);
  `--rms` also prints the rms of the de-meaned Bx (what `final_design_12cm.py` minimizes in expectation). Errors are uniform within +-tol; the field is linearized in the errors and checked against
  exact magpylib on a few trials (`--check`).

## Running on MIT ORCD Engaging

`engaging/sweep.sh` documents the environment it expects: a conda env at `~/mag72-env` (Python 3.12, numpy 2.2.6, scipy
1.18.1, pandas 3.0.6, magpylib 4.5.1, gurobipy 13.0.3, openpyxl) and `module load gurobi/13.0.2` for the MIT token-server
license. Copy the repo's `field_design_12cm.py`, `final_design_12cm.py` and `utilities/` to `~/magnet_design`, then from
there `sbatch utilities/engaging/sweep.sh` (mit_normal, 8 CPUs per task: the QOS allows 96 CPUs per user, so all 12
tasks run at once). A duplicate on `--partition=mit_preemptable --requeue --export=ALL,OUT=results/12cm/final_pre`
usually starts much sooner; preempted tasks restart from scratch. Login needs Kerberos + Duo
(`ssh -fN <kerb>@orcd-login.mit.edu` with an SSH ControlMaster so later commands reuse it); jobs keep running with the
laptop off. Pull results with `rsync -az <host>:magnet_design/results/12cm/final_pre/ results/12cm/final_pre/`.
