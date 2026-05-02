#!/bin/bash
#SBATCH --job-name=phyloscanner_preprocess_job
#SBATCH --output=ps_preprocess_%j.log
#SBATCH --error=ps_preprocess_%j.err
#SBATCH --time=00:30:00
#SBATCH --partition=general
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=short

set -euo pipefail

# --------------------------------------------------
# CONFIG
# --------------------------------------------------
SIM_DIR="/tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Simulation/mut_4/sim2_"
CONTAINER="/tudelft.net/staff-umbrella/OutbreakReconstruction/containers/preprocess_phyloscanner.sif"
THREADS=4

# --------------------------------------------------
# LOOP OVER OUTBREAKS
# --------------------------------------------------
for OUTBREAK_DIR in "$SIM_DIR"/outbreak*; do
    [ -d "$OUTBREAK_DIR" ] || continue

    PHYLO_DIR="$OUTBREAK_DIR/phyloscanner"
    [ -d "$PHYLO_DIR" ] || continue

    REF_SRC="$OUTBREAK_DIR/ref_seq.fasta"
    REF_DST="$PHYLO_DIR/ref_seq.fasta"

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
    # Index reference (once)
    # --------------------------------------------------
    if [ ! -f ref_seq.fasta.bwt ]; then
        apptainer exec "$CONTAINER" bwa index ref_seq.fasta
    fi

    # --------------------------------------------------
    # Align all hosts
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
          "bwa mem -t $THREADS -L 100000,100000 ref_seq.fasta $READS \
           | samtools sort -o ${HOST}.bam"

        apptainer exec "$CONTAINER" samtools index "${HOST}.bam"
    done

    # --------------------------------------------------
    # Cleanup: keep ONLY BAM + BAI
    # --------------------------------------------------
    echo "  Cleaning up $PHYLO_DIR"

    rm -f \
        ref_seq.fasta.amb \
        ref_seq.fasta.ann \
        ref_seq.fasta.bwt \
        ref_seq.fasta.pac \
        ref_seq.fasta.sa

done

