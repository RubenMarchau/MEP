#!/bin/bash
#SBATCH --job-name=phyloscanner_full
#SBATCH --output=ps_full_%j.log
#SBATCH --error=ps_full_%j.err
#SBATCH --time=60:00:00
#SBATCH --partition=insy,general
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --qos=long
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl

set -euo pipefail

# --------------------------------------------------
# GLOBAL PATHS
# --------------------------------------------------
SIM_DIR="/tudelft.net/staff-umbrella/OutbreakReconstruction/Simulation/ps_1/sim_2_5e_05"
GLOBAL_OUT="/tudelft.net/staff-umbrella/OutbreakReconstruction/Output/ps_1/sim_2_5e_05_2/phyloscanner"

PYTHON_SIF="/tudelft.net/staff-umbrella/OutbreakReconstruction/containers/python-phyloscanner.sif"
R_SIF="/tudelft.net/staff-umbrella/OutbreakReconstruction/containers/r-phyloscanner.sif"

TIME_DIR=/tudelft.net/staff-umbrella/OutbreakReconstruction
TIME_LOG="${TIME_DIR}/phyloscanner2_timing_5e_05.txt"
echo "outbreak,duration_bootstraps,duration_phylo2" > "$TIME_LOG"

PHYLOSCANNER_ROOT=/usr/local/phyloscanner

THREADS=$SLURM_CPUS_PER_TASK
BOOTSTRAPS=10
SEED=$RANDOM

export OMP_NUM_THREADS=$THREADS
export OPENBLAS_NUM_THREADS=$THREADS
export MKL_NUM_THREADS=$THREADS
export NUMEXPR_NUM_THREADS=$THREADS
export OMP_DYNAMIC=false

MAX_N_OUTBREAKS=100

#ARRAY_ID=${SLURM_ARRAY_TASK_ID}
#ARRAY_TOTAL=${SLURM_ARRAY_TASK_COUNT}

#BLOCK_SIZE=$(( (MAX_N_OUTBREAKS + ARRAY_TOTAL - 1) / ARRAY_TOTAL ))

#START=$(( (ARRAY_ID - 1) * BLOCK_SIZE + 1 ))
#END=$(( ARRAY_ID * BLOCK_SIZE ))

#if [ "$END" -gt "$MAX_N_OUTBREAKS" ]; then
#    END=$MAX_N_OUTBREAKS
#fi

START=1
END=$MAX_N_OUTBREAKS

#echo "Array job $ARRAY_ID processing outbreaks $START to $END"

# --------------------------------------------------
# LOOP OVER OUTBREAKS
# --------------------------------------------------
for (( i=START; i<=END; i++ )); do

  OB="${SIM_DIR}/outbreak${i}"

  [ -d "$OB" ] || continue

  OB_NAME="outbreak${i}"

  echo
  echo "========================================="
  echo "Processing $OB_NAME"
  echo "========================================="

  BASE_DIR="$OB/phyloscanner/phyloscanner"

  ALIGN_DIR="$BASE_DIR/AlignedReads"
  RAXML_DIR="$BASE_DIR/RAxMLfiles"
  TREES_DIR="$BASE_DIR/trees_for_analysis"

  OUT_DIR="$GLOBAL_OUT/$OB_NAME"
  OUTPUT_PREFIX="phyloscanner_output"

  FASTA="$ALIGN_DIR/AlignedReadsInWindow_1_to_9646.fasta"
  PREFIX="$RAXML_DIR/InWindow_1_to_9646_bootstrap"

  mkdir -p "$RAXML_DIR" "$TREES_DIR" "$OUT_DIR"
  cd "$BASE_DIR"

  start_time=$(date +%s)

  # --------------------------------------------------
  # 1. RAxML
  # --------------------------------------------------
  if [ ! -f "$PREFIX.raxml.bestTree" ]; then
    echo "Running RAxML-NG"

    apptainer exec \
      --env OMP_NUM_THREADS=$THREADS \
      --env OPENBLAS_NUM_THREADS=$THREADS \
      --env MKL_NUM_THREADS=$THREADS \
      "$PYTHON_SIF" \
      raxml-ng \
        --all \
        --msa "$FASTA" \
        --model GTR+F+R6 \
        --prefix "$PREFIX" \
        --bs-trees "$BOOTSTRAPS" \
        --seed "$SEED" \
        --threads auto{$SLURM_CPUS_PER_TASK} \
        --redo 

  else
    echo "Skipping RAxML (already exists)"
  fi

  # --------------------------------------------------
  # 2. Prepare trees
  # --------------------------------------------------
  if [ ! -f "$TREES_DIR/bestML.tree" ]; then
    echo "Preparing trees"

    cp "$PREFIX.raxml.bestTree" "$TREES_DIR/bestML.tree"

    if [ -f "$PREFIX.raxml.bestTreeCollapsed" ]; then
       cp "$PREFIX.raxml.bestTreeCollapsed" "$TREES_DIR/bestML.collapsed.tree"
    fi

    apptainer exec "$R_SIF" Rscript - <<EOF
library(ape)
trees <- read.tree("$PREFIX.raxml.bootstraps")
dir.create("$TREES_DIR", showWarnings = FALSE)
for (i in seq_along(trees)) {
  write.tree(
    trees[[i]],
    file = sprintf("$TREES_DIR/bs_%04d.tree", i)
  )
}
EOF
  else
    echo "Skipping tree preparation (already done)"
  fi

  end_bootstrap_time=$(date +%s)
  duration_bootstrap=$((end_bootstrap_time - start_time))

  # --------------------------------------------------
  # 3. Run phyloscanner
  # --------------------------------------------------

  if [ ! -f "$OUT_DIR/${OUTPUT_PREFIX}_hostRelationSummary.csv" ]; then
    echo "Running phyloscanner analysis"

    cd "$OUT_DIR"

    apptainer exec \
      --cleanenv \
      --bind /tudelft.net/staff-umbrella/OutbreakReconstruction \
      --env PYTHONPATH=${PHYLOSCANNER_ROOT} \
      "$R_SIF" \
      Rscript /usr/local/phyloscanner/phyloscanner_analyse_trees.R \
      "$TREES_DIR/" \
      "phyloscanner_output" \
      s,0 \
      --treeFileExtension .tree \
      --overwrite

     cd "$BASE_DIR"
  else
    echo "Skipping phyloscanner (output exists)"
  fi

  end_time_phylo=$(date +%s)
  duration_phylo=$((end_time_phylo - end_bootstrap_time))  

  echo "outbreak${i},${duration_bootstrap},${duration_phylo}" >> "$TIME_LOG"

  echo "Finished $(basename "$OB")"

done

echo "ALL OUTBREAKS DONE"

