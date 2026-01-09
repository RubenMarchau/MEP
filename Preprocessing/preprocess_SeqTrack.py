import sys
import re
from collections import Counter, defaultdict
from Bio import SeqIO
import numpy as np
from pathlib import Path


def consensus_per_host_fasta(fasta_path, output_path):
    hosts = defaultdict(list)

    # Parse FASTA ONCE
    for record in SeqIO.parse(fasta_path, "fasta"):
        seq = str(record.seq).upper()
        rid = record.id

        host = rid.split("_")[0]                 # e.g. host3
        freq = float(rid.split("freq")[-1])      # e.g. 0.27

        hosts[host].append((seq, freq))

    with open(output_path, "w") as f:
        for host, records in hosts.items():
            sequences = [s for s, _ in records]
            freqs = [fr for _, fr in records]

            consensus = consensus_from_sequences(sequences, freqs)

            f.write(f">{host}_consensus\n")
            f.write(consensus + "\n")


def consensus_from_sequences(sequences, freqs):
    if len(sequences) == 0:
        raise ValueError("No sequences")

    for i, freq in enumerate(freqs):
        if freq > 0.5:
            return sequences[i]

    seq_len = len(sequences[0])
    for seq in sequences:
        if len(seq) != seq_len:
            raise ValueError("All sequences must be the same length")

    consensus = []
    nucs = ["A", "C", "G", "T"]

    for i in range(seq_len):
        counts = [0, 0, 0, 0]

        for j, seq in enumerate(sequences):
            if seq[i] == "A":
                counts[0] += freqs[j]
            elif seq[i] == "C":
                counts[1] += freqs[j]
            elif seq[i] == "G":
                counts[2] += freqs[j]
            elif seq[i] == "T":
                counts[3] += freqs[j]

        # include a insert function


        consensus.append(nucs[np.argmax(counts)])

    return "".join(consensus)


def main(input_root):

    base_dir = Path(input_root).resolve()

    if not base_dir.exists():
        sys.exit(f"ERROR: directory does not exist: {base_dir}")

    print(f"Processing outbreaks are in {base_dir}")

    for outbreak_folder in (base_dir.iterdir()):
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

        seqtrack_dir = outbreak_folder / "input_data"
        output_fasta = seqtrack_dir / "aligned.fasta"

        if not input_fasta.exists():
            print(f"Skipping {outbreak_folder.name}: no input FASTA")
            continue

        seqtrack_dir.mkdir(exist_ok=True)

        consensus_per_host_fasta(input_fasta, output_fasta)

        print(f"{outbreak_folder.name}: wrote {output_fasta}", flush=True)       

if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(
            "Usage:\n"
            "  python preprocess_SeqTrack.py /path/to/test_sim"
        )

    main(sys.argv[1])