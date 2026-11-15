#!/bin/bash
# Slurm array on MIT ORCD Engaging: final 72 mT design sweep (final_design_12cm.py), then a Monte Carlo
# as-built check of each result (utilities/tolerance_12cm.py, +-0.1 mm, +-1.5 deg, +-3% Br).
# One task per (max length, magnet-count slack). Outputs: results/12cm/final/<tag>.{log,json,xlsx},
# <tag>_placements.csv, <tag>_tol.txt. Submit from the repo root on Engaging:
#   sbatch utilities/engaging/sweep.sh
# Python env: conda env at ~/mag72-env (python 3.12, numpy 2.2.6, scipy 1.18.1, pandas 3.0.6, magpylib 4.5.1,
# gurobipy 13.0.3, openpyxl); Gurobi license: the gurobi/13.0.2 module (MIT token server).
#SBATCH --job-name=mag72
#SBATCH --partition=mit_normal
#SBATCH --array=0-11
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --output=results/12cm/final/slurm-%A_%a.out

# The 50 ppm cap is what limits B0 at these lengths: at 345 mm, margin 2 (optimize to 48 ppm) reaches >= 75 mT but
# margin 3 (47 ppm) is proven to top out at 70.96 mT. So the margin is swept too (the dense 20k-point check decides).
LENGTHS=(345 340 335)
MARGINS=(1 2)
SLACKS=(0 0.02)
i=$SLURM_ARRAY_TASK_ID
SK=${SLACKS[$((i % 2))]}; MG=${MARGINS[$((i / 2 % 2))]}; L=${LENGTHS[$((i / 4))]}
TAG=L${L}_m${MG}_s${SK}
T_COUNT=${T_COUNT:-7200}; T_VAR=${T_VAR:-5400}; T_LEN=${T_LEN:-1800}; T_START=${T_START:-300}

module load gurobi/13.0.2                       # sets GRB_LICENSE_FILE to the MIT token server
PY=$HOME/mag72-env/bin/python
cd "$SLURM_SUBMIT_DIR"
OUT=${OUT:-results/12cm/final}; mkdir -p $OUT
echo "task $SLURM_ARRAY_TASK_ID: max length $L mm, margin $MG ppm, count slack $SK, host $(hostname), $(date)"
$PY -u final_design_12cm.py $OUT/$TAG.xlsx --b0 72 --max-length $L --slack-count $SK --sensors 1200 --margin $MG \
    --t-start $T_START --t-count $T_COUNT --t-var $T_VAR --t-len $T_LEN --jobs 8 --threads 8 --polish 600 > $OUT/$TAG.log 2>&1
echo "design exit $? $(date)"
[ -f $OUT/${TAG}_placements.csv ] && $PY -u utilities/tolerance_12cm.py $OUT/${TAG}_placements.csv --pos-tol 0.1 \
    --trials 2000 --rms --check 3 > $OUT/${TAG}_tol.txt 2>&1
echo "all done $(date)"
