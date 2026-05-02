#!/bin/bash
#SBATCH --job-name=badtrip
#SBATCH --output=badtrip_%A_%a.log
#SBATCH --error=badtrip_%A_%a.err
#SBATCH --time=52:00:00
#SBATCH --partition=insy,general
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=long
#SBATCH --gres=gpu:1
#SBATCH --array=1-4

set -euo pipefail

# --------------------------------------------------
# CONFIG
# --------------------------------------------------
SIMDIR="/tudelft.net/staff-umbrella/OutbreakReconstruction/Simulation/noise_4/k_300"
OUTDIR_BASE="/tudelft.net/staff-umbrella/OutbreakReconstruction/Output/noise_4/k_300"
BEAST_CONTAINER="/tudelft.net/staff-umbrella/OutbreakReconstruction/containers/beast_gpu.sif"
PY_CONTAINER="/tudelft.net/staff-umbrella/OutbreakReconstruction/containers/python-preprocess.sif"

THREADS=${SLURM_CPUS_PER_TASK}

POSTPROC_SCRIPT="/tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Tools/Badtrip/Make_transmission_tree_alternative.py"
BADTRIP_OUTDIR="$OUTDIR_BASE/badtrip3"

mkdir -p "$BADTRIP_OUTDIR"

MAX_N_OUTBREAKS=100
ARRAY_ID=${SLURM_ARRAY_TASK_ID}
ARRAY_TOTAL=${SLURM_ARRAY_TASK_COUNT}

BLOCK_SIZE=$(( (MAX_N_OUTBREAKS + ARRAY_TOTAL - 1) / ARRAY_TOTAL ))

START=$(( (ARRAY_ID - 1) * BLOCK_SIZE + 1 ))
END=$(( ARRAY_ID * BLOCK_SIZE ))

if [ "$END" -gt "$MAX_N_OUTBREAKS" ]; then
    END=$MAX_N_OUTBREAKS
fi

# --------------------------------------------------
# LOOP OVER OUTBREAKS
# --------------------------------------------------
for (( i=START; i<=END; i++ )); do

    OUTBREAK_DIR="$SIMDIR/outbreak$i"
    OUTBREAKNAME="outbreak$i"

    [ -d "$OUTBREAK_DIR" ] || continue

    XML="$OUTBREAK_DIR/badtrip3.xml"
    ALIGN="$OUTBREAK_DIR/inputAlignment.txt"
    TREES="$OUTBREAK_DIR/badtrip3.trees"

    OUTFILE="$BADTRIP_OUTDIR/${OUTBREAKNAME}"

    # ------------------------------------------
    # Basic checks
    # ------------------------------------------
    if [ ! -s "$ALIGN" ] || [ -z "$(tr -d '[:space:]' < "$ALIGN")" ]; then
        echo "Skipping $OUTBREAKNAME: empty alignment"
        continue
    fi

    if [ ! -f "$XML" ]; then
        echo "Skipping $OUTBREAKNAME: XML missing"
        continue
    fi

    # ------------------------------------------
    # Skip fully completed
    # ------------------------------------------
    if [ -s "${OUTFILE}_network.txt" ]; then
        echo "Skipping $OUTBREAKNAME: already fully processed"
        continue
    fi

    echo "=================================================="
    echo "Processing: $OUTBREAKNAME (Array $ARRAY_ID)"
    echo "=================================================="

    # ------------------------------------------
    # ALWAYS RUN BEAST (overwrite mode)
    # ------------------------------------------
    echo "Running BEAST (overwrite) for $OUTBREAKNAME"

    echo "GPU check:"
    nvidia-smi

    BEAST_START=$(date +%s)

    BEAST_CMD=(
        beast
        -threads "$THREADS"
        -working
        -overwrite
        -beagle_GPU
        -beagle_order GPU,CPU
        -beagle_single
    )

    if ! apptainer exec \
        --nv \
        --bind /tudelft.net:/tudelft.net \
        "$BEAST_CONTAINER" \
        "${BEAST_CMD[@]}" \
        "$XML"
    then
        echo "BEAST FAILED for $OUTBREAKNAME"
        continue
    fi

    BEAST_END=$(date +%s)
    BEAST_TIME=$((BEAST_END - BEAST_START))

    echo "BEAST runtime: ${BEAST_TIME}s (~$((BEAST_TIME/60)) min)"

    # ------------------------------------------
    # POST-PROCESSING
    # ------------------------------------------
    if [ ! -s "$TREES" ]; then
        echo "Skipping Python: trees missing"
        continue
    fi

    echo "Running post-processing for $OUTBREAKNAME"

    PY_START=$(date +%s)

    if ! apptainer exec \
        --bind /tudelft.net:/tudelft.net \
        "$PY_CONTAINER" \
        python "$POSTPROC_SCRIPT" \
        -i "$TREES" \
        -o "$OUTFILE"
    then
        echo "Post-processing FAILED for $OUTBREAKNAME"
        continue
    fi

    PY_END=$(date +%s)
    PY_TIME=$((PY_END - PY_START))

    echo "Python runtime: ${PY_TIME}s (~$((PY_TIME/60)) min)"
    echo "Finished: $OUTBREAKNAME"

done

echo "All outbreaks processed."
