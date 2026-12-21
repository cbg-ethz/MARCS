#!/bin/bash
# job_array_noGenAML.sh — SLURM array on Euler, submitted FROM this folder:  cd euler_refit_noGenAML && sbatch job_array_noGenAML.sh
# Copy the module / conda lines from ../../../pipeline/class_learning/job_LOCO_Tazi_dropconst.sh (same R + clustNet) into the marked block,
# and align --time / --mem with that file.
# Tasks 1-100: k = 7, restarts 1-100 (primary). Tasks 101-240: k = 5,6,8,9,10,11,12 x restarts 1-20 (information-criterion check).
#SBATCH --job-name=marcs_noGenAML
#SBATCH --array=1-240
#SBATCH --time=24:00:00
#SBATCH --mem-per-cpu=8G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/noGenAML_%A_%a.out
# ---- module / environment block: copy from ../../../pipeline/class_learning/job_LOCO_Tazi_dropconst.sh ----
# module load ...
# ----------------------------------------------------------------------------------------------------
cd "$SLURM_SUBMIT_DIR"
T=$SLURM_ARRAY_TASK_ID
if [ "$T" -le 100 ]; then K=7; R=$T
else T2=$((T-101)); KS=(5 6 8 9 10 11 12); K=${KS[$((T2/20))]}; R=$((T2%20+1)); fi
Rscript --vanilla 02_fit_one.R "$K" "$R"
