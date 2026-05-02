#!/bin/bash
#SBATCH --job-name=run_phyloscanner_batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=32:00:00
#SBATCH --output=phyloscanner_%j.log
#SBATCH --error=phyloscanner_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=medium

set -euo pipefail

THREADS=$SLURM_CPUS_PER_TASK

export OMP_NUM_THREADS=$THREADS
export OMP_THREAD_LIMIT=$THREADS

export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

export OMP_PROC_BIND=true
export OMP_PLACES=cores

# -------------------------------------------------
# Paths
# -------------------------------------------------
PYTHON_SIF=/tudelft.net/staff-umbrella/OutbreakReconstruction/containers/python-phyloscanner.sif
BASE_DIR=/tudelft.net/staff-umbrella/OutbreakReconstruction/Simulation/ps_1/sim_2_1e_03
TIME_DIR=/tudelft.net/staff-umbrella/OutbreakReconstruction
TIME_LOG="${TIME_DIR}/phyloscanner_timing_1e_03.txt"
PHYLOSCANNER_ROOT=/usr/local/phyloscanner
MAKE_TREES=/usr/local/phyloscanner/phyloscanner_make_trees.py

echo "Loop over outbreaks"

MAX_N_OUTBREAKS=100

#ARRAY_ID=${SLURM_ARRAY_TASK_ID}
#ARRAY_TOTAL=${SLURM_ARRAY_TASK_COUNT}

#BLOCK_SIZE=$(( (MAX_N_OUTBREAKS + ARRAY_TOTAL - 1) / ARRAY_TOTAL ))

#START=$(( (ARRAY_ID - 1) * BLOCK_SIZE + 1 ))
#END=$(( ARRAY_ID * BLOCK_SIZE ))

#if [ "$END" -gt "$MAX_N_OUTBREAKS" ]; then
#    END=$MAX_N_OUTBREAKS
#fi

RAXML_CMD="raxml-ng --model GTR+F+R6 --seed 1 --threads auto{$THREADS}"

#START=${SLURM_ARRAY_TASK_ID}
#END=${SLURM_ARRAY_TASK_ID}

START=1
END=100

#echo "Task $ARRAY_ID processes outbreaks $START to $END"

echo "outbreak,start_time,end_time,duration_seconds" > "$TIME_LOG"

# -------------------------------------------------
# Loop over outbreaks
# -------------------------------------------------
for (( i=START; i<=END; i++ )); do


  OB=${BASE_DIR}/outbreak${i}

  if [ ! -d "$OB" ]; then
        echo "Skipping outbreak$i (does not exist)"
        continue
  fi

  echo "Processing outbreak$i"

  # Start timer
  start_time=$(date +%s)

  cd "$OB"

  BESTTREE="$OB/phyloscanner/phyloscanner/RAxMLfiles/InWindow_1_to_9646.raxml.bestTree"

  if [ ! -f "$BESTTREE" ]; then
    echo "Running phyloscanner_make_trees"

    cd "$OB/phyloscanner"

    apptainer exec \
      --cleanenv \
      --bind /tudelft.net/staff-umbrella/OutbreakReconstruction \
      --env PYTHONPATH=${PHYLOSCANNER_ROOT} \
      --env OMP_NUM_THREADS=$THREADS \
      --env OMP_THREAD_LIMIT=$THREADS \
      --env OPENBLAS_NUM_THREADS=1 \
      --env MKL_NUM_THREADS=1 \
      --env NUMEXPR_NUM_THREADS=1 \
      "$PYTHON_SIF" \
      python2 "$MAKE_TREES" \
        InputFileList.csv \
        --windows 1,9646 \
        --merging-threshold-a 1 \
        -OD phyloscanner \
        -MC 1 \
        -MTA 0 \
        --x-raxml "$RAXML_CMD" \
        --dont-check-duplicates 

  else
    echo "Skipping phyloscanner_make_trees (already done)"
  fi 

  # end timer
  end_time=$(date +%s)
  duration=$((end_time - start_time))

  echo "Outbreak$i took ${duration} seconds"

  echo "outbreak${i},${start_time},${end_time},${duration}" >> "$TIME_LOG"

done


