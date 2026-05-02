#!/bin/bash
#SBATCH --job-name=ps_preprocess_job
#SBATCH --output=ps_preprocess_%j.log
#SBATCH --error=ps_preprocess_%j.err
#SBATCH --time=03:00:00
#SBATCH --partition=insy,general
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=short

set -euo pipefail

# --------------------------------------------------
# CONFIG
# --------------------------------------------------
SIM_DIR="/tudelft.net/staff-umbrella/OutbreakReconstruction/Simulation/ps_1/sim_2_1e_06"
CONTAINER="/tudelft.net/staff-umbrella/OutbreakReconstruction/containers/align.sif"
THREADS=1

# --------------------------------------------------
# LOOP OVER OUTBREAKS
# --------------------------------------------------
for OUTBREAK_DIR in "$SIM_DIR"/outbreak*; do
    [ -d "$OUTBREAK_DIR" ] || continue

    PHYLO_DIR="$OUTBREAK_DIR/phyloscanner"
    [ -d "$PHYLO_DIR" ] || continue

    REF_SRC="$OUTBREAK_DIR/ref_seq.fasta"

    if [ ! -f "$REF_SRC" ]; then
        echo "Skipping $OUTBREAK_DIR (no ref_seq.fasta)"
        continue
    fi

    echo "Processing $OUTBREAK_DIR"
    cd "$PHYLO_DIR"

    # --------------------------------------------------
    # Copy reference locally (if missing)
    # --------------------------------------------------
    if [ ! -f ref_seq.fasta ]; then
        cp "$REF_SRC" ref_seq.fasta
    fi

    # --------------------------------------------------
    # Align all hosts with minimap2
    # --------------------------------------------------
    for READS in H*_reads.fasta; do
        [ -f "$READS" ] || continue

        HOST=${READS%_reads.fasta}

        # Skip if BAM already exists
        if [ -f "${HOST}.bam" ]; then
            continue
        fi

        echo "  Aligning $HOST"

        apptainer exec "$CONTAINER" bash -c \
          "minimap2 -a -x asm5 -t $THREADS ref_seq.fasta $READS \
           | samtools sort -o ${HOST}.bam"

        apptainer exec "$CONTAINER" samtools index "${HOST}.bam"
    done

    # --------------------------------------------------
    # Cleanup (nothing minimap2-specific needed)
    # --------------------------------------------------
    echo "  Cleaning up $PHYLO_DIR"
    # minimap2 creates no index files -> nothing to remove

done

