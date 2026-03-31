import sys
import re
from collections import Counter, defaultdict
from Bio import SeqIO
import pandas as pd
import numpy as np
from pathlib import Path


def create_inputdata(outbreak_folder):

    pop_size = 3000

    m = re.search(r"outbreak(\d+)", outbreak_folder.name)
    if m is None:
        print(f"Skipping {outbreak_folder.name}: cannot extract index")

    # Locate fasta file
    fasta_file = list(outbreak_folder.glob("*outbreak*.fasta"))

    if len(fasta_file) != 1:
        raise FileNotFoundError("Expected exactly one outbreak FASTA")

    fasta_path = fasta_file[0]

    # Read sequences per host
    host_seqs = defaultdict(list)

    for record in SeqIO.parse(fasta_path, "fasta"):

        m = re.match(r"(host\d+)", record.id)
        if m is None:
            raise ValueError(f"Cannot find host Id in record id: {record.id}")

        host = m.group(1)

        freq = float(((record.id).split("freq"))[-1])
        host_seqs[host].append([str(record.seq), freq])

    # Checks
    all_seqs = [seq for seqs in host_seqs.values() for seq, _ in seqs]
    seq_lengths = {len(s) for s in all_seqs}

    if len(seq_lengths) != 1:
        raise ValueError ("Sequences are not all the same length")

    L = seq_lengths.pop()

    # Find polymorphic sites
    poly_pos = []

    for i in range(L):
        column = {seq[i] for seq in all_seqs}
        if len(column) > 1:
            poly_pos.append(i)

    host_counts = defaultdict(list)

    # Build dict to write badtrip input data
    for pos in poly_pos:
        for host, seqs in host_seqs.items():
            A = C = G = T = 0

            for seq, freq in seqs:
                n = round((freq * pop_size), 2)
                nt = seq[pos]

                if nt == "A":
                    A += n
                elif nt == "C":
                    C += n
                elif nt == "G":
                    G += n
                elif nt == "T":
                    T += n

            host_counts[host].append([A, C, G, T])

    # Write the inputAlignment
    n_sites = len(poly_pos)
    outfile = outbreak_folder / "inputAlignment.txt"

    with open(outfile, "w") as f:

        header = "\t".join(f"S_{host}" for host in host_counts.keys())
        f.write(header + "\n")

        for site_idx in range(n_sites):
            row = []

            for host in host_counts.keys():
                A, C, G, T = host_counts[host][site_idx]
                row.append(f"{int(A)}-{int(C)}-{int(G)}-{int(T)}")
                # row.append(f"{A}-{C}-{G}-{T}")

            f.write("\t".join(row) + "\n")


def create_inputEpiData(outbreak_folder, time_data=None):

    epi_file = list(outbreak_folder.glob("*epidata*.csv") )

    if len(epi_file) != 1:
        raise FileNotFoundError("Expected only one epifile")

    epi_file = epi_file[0]

    epi_data = pd.read_csv(epi_file)

    required_cols = {"inf.ID", "inf.times", "rec.times"}
    if not required_cols.issubset(epi_data.columns):
        raise ValueError(f"Epidata file must contain {required_cols}")

    outfile = outbreak_folder / "inputEpiData.txt"

    with open(outfile, "w") as f:
        for i, row in epi_data.iterrows():
            host_label = f"host_{row['inf.ID']}"

            if time_data is not None:
                inf_time, _, rec_time = time_data
            else:
                inf_time = int(row["inf.times"])
                rec_time = int(row["rec.times"])

            f.write(f"{host_label}\t{inf_time}\t{rec_time}\n")


def create_sample_data(outbreak_folder, time_data=None):

    sample_file = list(outbreak_folder.glob("*sample_data*.csv"))

    if len(sample_file) != 1:
        raise FileNotFoundError("Expected exactly one sample_data CSV")

    sample_path = sample_file[0]

    sample_data = pd.read_csv(sample_path)

    required_cols = {"pID", "sampleID", "sampletimes"}
    if not required_cols.issubset(sample_data.columns):
        raise ValueError(f"sample_data must contain columns {required_cols}")

    outfile = outbreak_folder / "inputSampleData.txt"

    with open(outfile, "w") as f:
        for _, row in sample_data.iterrows():
            host = f"host_{int(row['pID'])}"
            sample = f"S_host{int(row['pID'])}"

            if time_data is not None:
                _, sample_time, _ = time_data
                time = sample_time
            else:
                time = int(row["sampletimes"])

            f.write(f"{host}\t{sample}\t{time}\n")


def main(input_path, time_data=None):

    base_dir = Path(input_path).resolve()

    if not base_dir.exists():
        sys.exit(f"ERROR: directory does not exist: {base_dir}")

    print(f"Processing outbreaks are in {base_dir}")

    for outbreak_folder in (base_dir.iterdir()):

        if not outbreak_folder.is_dir():
            continue

        create_inputdata(outbreak_folder)

        create_inputEpiData(outbreak_folder, time_data)

        create_sample_data(outbreak_folder, time_data)


if __name__ == "__main__":
    if len(sys.argv) not in [2, 5]:
        sys.exit(
            "Usage:\n"
            "  python preprocess_badtrip.py /path/to/test_sim [inf sample rem]"
        )

    input_path = sys.argv[1]

    if len(sys.argv) == 5:
        time_data = [float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])]
    else:
        time_data = None

    main(input_path, time_data)
