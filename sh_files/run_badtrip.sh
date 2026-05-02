#!/bin/bash
#SBATCH --job-name=badtrip
#SBATCH --output=badtrip_%A_%a.log
#SBATCH --error=badtrip_%A_%a.err
#SBATCH --time=72:00:00
#SBATCH --partition=insy,general
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=long
#SBATCH --array=1-3

set -euo pipefail

# --------------------------------------------------
# CONFIG
# --------------------------------------------------
SIMDIR="/tudelft.net/staff-umbrella/OutbreakReconstruction/Simulation/noise_4/k_30"
OUTDIR_BASE="/tudelft.net/staff-umbrella/OutbreakReconstruction/Output/noise_4/k_30"

BEAST_CONTAINER="/tudelft.net/staff-umbrella/OutbreakReconstruction/containers/beast.sif"
PY_CONTAINER="/tudelft.net/staff-umbrella/OutbreakReconstruction/containers/python-preprocess.sif"

THREADS=${SLURM_CPUS_PER_TASK}

POSTPROC_SCRIPT="/tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Tools/Badtrip/Make_transmission_tree_alternative.py"
BADTRIP_OUTDIR="$OUTDIR_BASE/badtrip3"

mkdir -p "$BADTRIP_OUTDIR"

RUN_ID=${SLURM_JOB_ID}
RUN_DIR="$BADTRIP_OUTDIR/run_${RUN_ID}"
mkdir -p "$RUN_DIR"

TIMEFILE="$RUN_DIR/time_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}_badtrip.txt"
echo -e "Outbreak\tBEAST_time_sec\tPYTHON_time_sec" > "$TIMEFILE"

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

    OUTFILE="$BADTRIP_OUTDIR/${OUTBREAKNAME}_network.txt"

    # --------------------------------------------------
    # SKIP CONDITIONS
    # --------------------------------------------------
    if [ -s "$OUTFILE" ]; then
        echo "Skipping $OUTBREAKNAME: already finished"
        continue
    fi

    if [ ! -s "$ALIGN" ] || [ -z "$(tr -d '[:space:]' < "$ALIGN")" ]; then
        echo "Skipping $OUTBREAKNAME: empty alignment"
        continue
    fi

    if [ ! -f "$XML" ]; then
        echo "Skipping $OUTBREAKNAME: XML missing"
        continue
    fi

    echo "=================================================="
    echo "Running BEAST on: $OUTBREAKNAME"
    echo "=================================================="

    rm -f "$OUTBREAK_DIR"/badtrip3.log \
      "$OUTBREAK_DIR"/badtrip3.trees \
      "$OUTBREAK_DIR"/badtrip3.xml.state

    # --------------------------------------------------
    # RUN BEAST (NO RESUME)
    # --------------------------------------------------
    BEAST_START=$(date +%s)

    if ! apptainer exec \
        --bind /tudelft.net:/tudelft.net \
        "$BEAST_CONTAINER" \
        beast -threads "$THREADS" -working "$XML"
    then
        echo "BEAST FAILED for $OUTBREAKNAME"
        continue
    fi

    BEAST_END=$(date +%s)
    BEAST_TIME=$((BEAST_END - BEAST_START))

    echo "BEAST runtime: ${BEAST_TIME} sec"

    if [ ! -s "$TREES" ]; then
        echo "Skipping $OUTBREAKNAME: trees missing"
        continue
    fi

    # --------------------------------------------------
    # POST-PROCESSING
    # --------------------------------------------------
    PY_START=$(date +%s)

    if ! apptainer exec \
        --bind /tudelft.net:/tudelft.net \
        "$PY_CONTAINER" \
        python "$POSTPROC_SCRIPT" \
            -i "$TREES" \
            -o "$BADTRIP_OUTDIR/${OUTBREAKNAME}"
    then
        echo "Post-processing FAILED for $OUTBREAKNAME"
        continue
    fi

    PY_END=$(date +%s)
    PY_TIME=$((PY_END - PY_START))

    echo "Python runtime: ${PY_TIME} sec"

    # --------------------------------------------------
    # SAVE TIMING
    # --------------------------------------------------
    echo -e "${OUTBREAKNAME}\t${BEAST_TIME}\t${PY_TIME}" >> "$TIMEFILE"

    echo "Finished: $OUTBREAKNAME"

done

echo "All outbreaks processed."
