import sys
import re
from collections import Counter, defaultdict
from Bio import SeqIO
import numpy as np
from pathlib import Path
import shutil

def apply_threshold(fasta_path, output_path, threshold):

    hosts = defaultdict(list)

    for record in SeqIO.parse(fasta_path, "fasta"):
        seq = str(record.seq).upper()
        id = record.id

        host = id.split("_")[0]
        freq = float(id.split("freq")[-1])

        if freq >= threshold:
            hosts[host].append((seq, freq, id))


    with open(output_path, "w") as f:
        for host, records in hosts.items():
            freqs = [fr for _, fr, _ in records]

            total = sum(freqs)

            for seq, freq, old_id in records:
                new_freq = freq / total

                new_id = re.sub(r"freq[0-9\.eE+-]+",
                                f"freq{new_freq:.15f}",
                                old_id)
                
                f.write(f">{new_id}\n{seq}\n")


def main(input_root, output_root, threshold, copy_data=False):

    base_dir = Path(input_root).resolve()
    output_dir = Path(output_root).resolve()

    threshold = float(threshold)

    if not base_dir.exists():
        sys.exit(f"ERROR: directory does not exist: {base_dir}")

    output_dir.mkdir(parents=True, exist_ok=True)

    print(f"Processing outbreaks in {base_dir}")

    for outbreak_folder in base_dir.iterdir():

        if not outbreak_folder.is_dir():
            continue

        m = re.search(r"outbreak(\d+)", outbreak_folder.name)
        if m is None:
            print(f"Skipping {outbreak_folder.name}: cannot extract index")
            continue

        idx = m.group(1)

        input_fasta = outbreak_folder / f"outbreak_{idx}.fasta"

        if not input_fasta.exists():
            print(f"Skipping {outbreak_folder.name}: missing {input_fasta.name}")
            continue

        new_outbreak_folder = output_dir / outbreak_folder.name
        new_outbreak_folder.mkdir(parents=True, exist_ok=True)

        output_fasta = new_outbreak_folder / f"outbreak_{idx}.fasta"

        apply_threshold(input_fasta, output_fasta, threshold)

        # copy metadata files if requested
        if copy_data:

            epidata = outbreak_folder / f"epidata_{idx}.csv"
            sampledata = outbreak_folder / f"sample_data_{idx}.csv"
            ref_fasta = outbreak_folder / "ref_seq.fasta"

            if epidata.exists():
                shutil.copy2(epidata, new_outbreak_folder / epidata.name)

            if sampledata.exists():
                shutil.copy2(sampledata, new_outbreak_folder / sampledata.name)

            if ref_fasta.exists():
                shutil.copy2(ref_fasta, new_outbreak_folder / ref_fasta.name)


        print(f"Processed outbreak {idx}")


if __name__ == "__main__":

    if len(sys.argv) < 4:
        sys.exit(
            "Usage: python preprocess_noise.py input_dir output_dir threshold [copy_data]"
        )

    copy_data = False
    if len(sys.argv) == 5:
        copy_data = sys.argv[4].lower() == "true"

    main(sys.argv[1], sys.argv[2], sys.argv[3], copy_data)
