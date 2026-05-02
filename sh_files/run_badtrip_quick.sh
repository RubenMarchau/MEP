#!/bin/bash
#SBATCH --job-name=badtrip_post
#SBATCH --output=badtrip_post_%A_%a.log
#SBATCH --error=badtrip_post_%A_%a.err
#SBATCH --time=24:00:00
#SBATCH --partition=insy,general
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=medium
#SBATCH --array=0-8

set -euo pipefail

# --------------------------------------------------
# CONFIG
# --------------------------------------------------
SIMDIR="/tudelft.net/staff-umbrella/OutbreakReconstruction/Simulation/bat_2/sim_2_5e_04"
OUTDIR_BASE="/tudelft.net/staff-umbrella/OutbreakReconstruction/Output/bat_2/sim_2_5e_04"

PY_CONTAINER="/tudelft.net/staff-umbrella/OutbreakReconstruction/containers/python-preprocess.sif"
POSTPROC_SCRIPT="/tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Tools/Badtrip/Make_transmission_tree_alternative.py"

BADTRIP_OUTDIR="$OUTDIR_BASE/badtrip"
mkdir -p "$BADTRIP_OUTDIR"

# --------------------------------------------------
# FIXED OUTBREAK LIST
# --------------------------------------------------
OUTBREAKS=(1 11 21 31 41 51 71 81 92)

IDX=${SLURM_ARRAY_TASK_ID}
OUTBREAK_ID=${OUTBREAKS[$IDX]}

OUTBREAK_DIR="$SIMDIR/outbreak${OUTBREAK_ID}"
OUTBREAKNAME="outbreak${OUTBREAK_ID}"

TREES="$OUTBREAK_DIR/badtrip.trees"
OUTFILE="$BADTRIP_OUTDIR/${OUTBREAKNAME}_network.txt"

echo "Processing $OUTBREAKNAME"

# --------------------------------------------------
# SKIP CONDITIONS
# --------------------------------------------------
if [ -s "$OUTFILE" ]; then
    echo "Skipping: already processed"
    exit 0
fi

if [ ! -s "$TREES" ]; then
    echo "Skipping: trees file missing or empty"
    exit 0
fi

# --------------------------------------------------
# RUN PYTHON POST-PROCESSING
# --------------------------------------------------
apptainer exec \
    --bind /tudelft.net:/tudelft.net \
    "$PY_CONTAINER" \
    python "$POSTPROC_SCRIPT" \
        -i "$TREES" \
        -o "$BADTRIP_OUTDIR/${OUTBREAKNAME}"

echo "Finished $OUTBREAKNAME"
