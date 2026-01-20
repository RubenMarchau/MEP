import sys
from pathlib import Path
from Bio import SeqIO
from collections import defaultdict
import pandas as pd



def split_up_reads_with_inputfile(outbreak_dir, phyloscanner_dir):

    outbreak_dir = Path(outbreak_dir)
    phyloscanner_dir = Path(phyloscanner_dir)

    # --------------------------------------------------
    # 1. Locate metadata and fasta files
    # --------------------------------------------------
    meta_files = list(outbreak_dir.glob("*sample_data*.csv"))
    fasta_files = list(outbreak_dir.glob("*outbreak*.fasta"))

    if len(meta_files) != 1:
        raise FileNotFoundError("Expected exactly one sample_data CSV")

    if len(fasta_files) != 1:
        raise FileNotFoundError("Expected exactly one outbreak FASTA")

    meta_path = meta_files[0]
    fasta_path = fasta_files[0]

    # --------------------------------------------------
    # 2. Load metadata
    # --------------------------------------------------
    meta = pd.read_csv(meta_path)

    if "pID" not in meta.columns:
        raise ValueError("Metadata must be contain column called 'pID'")

    ids = meta["pID"].unique()

    ids_to_fasta = {
        id: phyloscanner_dir / f"H{id}_reads.fasta"
        for id in ids
    }

    host_records = defaultdict(list)

    for record in SeqIO.parse(fasta_path, "fasta"):
        for idx in ids:
            if record.id.startswith(f"host{idx}_"):
                title = record.id
                freq = float(title.split("freq")[-1])
                if freq > -0.1:
                    host_records[idx].append(record)
                    break

    for idx, records in host_records.items():
        SeqIO.write(records, ids_to_fasta[idx], "fasta")

    rows = []
    for pid in ids:
        rows.append([
            f"H{pid}.bam",
            "ref_seq.fasta",
            f"H{pid}"
        ])

    df = pd.DataFrame(rows)
    out_path = phyloscanner_dir / "InputFileList.csv"

    df.to_csv(out_path, index=False, header=False)


def main(input_root):

    base_dir = Path(input_root).resolve()

    if not base_dir.exists():
        sys.exit(f"ERROR: directory does not exist: {base_dir}")

    print(f"Processing outbreaks are in {base_dir}")

    for outbreak_dir in (base_dir.iterdir()):

        phyloscanner_dir = outbreak_dir / "phyloscanner"
        phyloscanner_dir.mkdir(exist_ok=True)

        split_up_reads_with_inputfile(outbreak_dir, phyloscanner_dir)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(
            "Usage:\n"
            "  python preprocess_juniper.py /path/to/test_sim"
        )

    main(sys.argv[1])