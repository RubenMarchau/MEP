#!/bin/bash
#SBATCH --job-name=preprocess_job
#SBATCH --output=preprocess_%j.log
#SBATCH --error=preprocess_%j.err
#SBATCH --time=00:30:00
#SBATCH --partition=insy,general
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=short

SIM_DIR="/tudelft.net/staff-umbrella/OutbreakReconstruction/Simulation/noise_1/thres_05"

#apptainer exec \
#  --bind /tudelft.net:/tudelft.net \
#  /tudelft.net/staff-umbrella/OutbreakReconstruction/containers/python-preprocess.sif \
#  python \
#  /tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Preprocessing/preprocess_SeqTrack.py \
#  "$SIM_DIR"

#apptainer exec \
#  --bind /tudelft.net:/tudelft.net \
#  /tudelft.net/staff-umbrella/OutbreakReconstruction/containers/python-preprocess.sif \
#  python \
#  /tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Preprocessing/preprocess_juniper.py \
#  "$SIM_DIR"

#apptainer exec \
#  --bind /tudelft.net:/tudelft.net \
#  /tudelft.net/staff-umbrella/OutbreakReconstruction/containers/python-preprocess.sif \
#  python \
#  /tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Preprocessing/preprocess_phyloscanner.py \
#  "$SIM_DIR"

apptainer exec \
  --bind /tudelft.net:/tudelft.net \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/containers/python-preprocess.sif \
  python \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Preprocessing/preprocess_badtrip.py \
  "$SIM_DIR" 

for OUTBREAK_DIR in "$SIM_DIR"/outbreak*; do
  [ -d "$OUTBREAK_DIR" ] || continue

  echo "Generating XML for $(basename "$OUTBREAK_DIR")"

  (
    cd "$OUTBREAK_DIR"

    apptainer exec \
      --bind /tudelft.net:/tudelft.net \
      /tudelft.net/staff-umbrella/OutbreakReconstruction/containers/python-preprocess.sif \
      python \
      /tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Preprocessing/badtrip_generate_xml.py \
      -a inputAlignment.txt \
      -e inputEpiData.txt \
      -s inputSampleData.txt \
      -o badtrip3 \
      -d 3000 \
      -m 500000 \
      -t True \
      -E False
  )
done
