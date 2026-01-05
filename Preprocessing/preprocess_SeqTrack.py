from collections import Counter, defaultdict
from Bio import SeqIO
import numpy as np
from pathlib import Path
import re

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

        consensus.append(nucs[np.argmax(counts)])

    return "".join(consensus)

base_dir = Path(__file__).resolve().parent / "test_sim"
print(base_dir)

for i, outbreak_folder in enumerate(base_dir.iterdir()):
    if not outbreak_folder.is_dir():
        continue

    m = re.search(r"outbreak(\d+)", outbreak_folder.name)
    if m is None:
        print(f"Skipping {outbreak_folder.name}: cannot extract index")
        continue

    idx = m.group(1)

    input_fasta = outbreak_folder / f"outbreak_{idx}.fasta"
    seqtrack_dir = outbreak_folder / "seqtrack"
    output_fasta = seqtrack_dir / "consensus_per_host.fasta"

    if not input_fasta.exists():
        print(f"Skipping {outbreak_folder.name}: no input FASTA")
        continue

    seqtrack_dir.mkdir(exist_ok=True)

    consensus_per_host_fasta(input_fasta, output_fasta)

    
