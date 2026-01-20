import sys
import re
import os
from collections import Counter, defaultdict
from Bio import SeqIO
import pandas as pd
from pathlib import Path
from datetime import datetime, timedelta



def timestep_to_date(timestep, steps_per_day=3, origin="1970-01-01"):
    """
    Convert simulation timestep to YYYY-MM-DD string.
    """
    days = timestep / steps_per_day
    origin_date = datetime.strptime(origin, "%Y-%m-%d")
    date = origin_date + timedelta(days=days)
    return date.strftime("%Y-%m-%d")

def read_fasta(fasta_path):
    # returns: dict {sequence_name: sequence_string}

    dict = {
        record.id: str(record.seq)
        for record in SeqIO.parse(fasta_path, "fasta")
    }

    return dict

def get_freq(header):
    # function that retrieves freq from fasta header

    match = header.split("freq")
    if match is None:
        raise ValueError(f"No frequency found in header: {header}")

    return float(match[-1])


def create_metadata(outbreak_dir):

    outbreak_dir = Path(outbreak_dir)
    input_data_dir = outbreak_dir / "input_data"

    file_name_path = input_data_dir / "metadata.tsv"

    sample_path = list(outbreak_dir.glob("*sample_data*.csv"))

    if len(sample_path) != 1:
        raise FileNotFoundError(
            f"Expected exactly one sample_data CSV in {outbreak_dir}, "
            f"found {len(sample_path)}"
        )

    sample_data = pd.read_csv(sample_path[0])

    metadata = pd.DataFrame({
        "sample": sample_data["pID"].apply(
            lambda pid: f"host{int(pid)}_consensus"
        ),
        "date": sample_data["sampletimes"].apply(timestep_to_date)
    })

    metadata.to_csv(file_name_path, sep="\t", index=False)


def find_outbreak_fasta(outbreak_dir):

    outbreak_dir = Path(outbreak_dir)

    matches = [
        p for p in outbreak_dir.iterdir()
        if p.is_file()
        and p.name.startswith("outbreak")
        and p.suffix == ".fasta"
    ]

    if len(matches) == 0:
        raise FileNotFoundError(
            f"No outbreak*.fasta file found in {outbreak_dir}"
        )

    if len(matches) > 1:
        raise RuntimeError(
            f"Multiple outbreak*.fasta files found: {matches}"
        )

    return matches[0]


def collect_host_sequences(metadata_path, outbreak_fasta_path):

    metadata = pd.read_csv(metadata_path, sep="\t")

    # initialize empty list for each ID in outbreak
    host_ids = {
        row["sample"]: row["sample"].replace("_consensus", "_")
        for _, row in metadata.iterrows()
    }
    host_sequences = {sample: [] for sample in host_ids}

    for record in SeqIO.parse(outbreak_fasta_path, "fasta"):
        header = record.description
        seq = str(record.seq)

        freq = get_freq(header)

        for sample_name, host_id in host_ids.items():

            pattern = rf"\b{host_id}\b|\b{host_id}(?=[^0-9])"

            if re.search(pattern, header):
                host_sequences[sample_name].append((seq, freq))
                break

    return host_sequences


def call_variants(reference, sequences_with_freqs):
    """
    Returns a list of variant records:
    (pos, ref_base, alt_base, allele_count)
    """
    L = len(reference)
    variants = []

    for pos in range(L):

        # find the reference nucleotide
        ref = reference[pos]

        alt_weights  = {}

        for seq, freq in sequences_with_freqs:
            base = seq[pos]
            if base != ref and base in "ACGT":
                alt_weights[base] = alt_weights.get(base, 0.0) + freq

        if not alt_weights:
            continue

        for alt, weight in alt_weights.items():
            variants.append((pos + 1, ref, alt, weight))

    return variants


def write_lofreq_vcf(filename, reference, variants, sample_name, depth=3000):

    by_pos = defaultdict(list)
    for pos, ref, alt, weight in variants:
        by_pos[pos].append((alt, weight))

    with open(filename, "w") as f:
        # Header
        f.write("##fileformat=VCFv4.2\n")
        f.write(f"##contig=<ID={sample_name},length={len(reference)}>\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

        # for pos, ref, alt, alt_weight in variants:
        #     af = alt_weight    # allele frequency
        #     alt_count = int(af*depth)
        #     info = f"AF={af:.6f};DP={depth};AC={alt_count}"
        #     f.write(f"{sample_name}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t{info}\n")

        for pos in sorted(by_pos):
            ref = reference[pos - 1]

            alts = []
            afs = []
            acs = []

            for alt, weight in by_pos[pos]:
                alts.append(alt)
                afs.append(f"{weight:.6f}")
                acs.append(str(int(round(weight * depth))))

            alt_str = ",".join(alts)
            af_str = ",".join(afs)
            ac_str = ",".join(acs)

            info = f"DP={depth};AF={af_str};AC={ac_str}"

            f.write(
                f"{sample_name}\t{pos}\t.\t{ref}\t{alt_str}\t.\tPASS\t{info}\n"
            )


def get_vcf_files(outbreak_path):

    outbreak_dir = Path(outbreak_path)

    input_data = outbreak_dir / "input_data"
    fasta_path = input_data / "aligned.fasta"
    outbreak_fasta_path = find_outbreak_fasta(outbreak_dir)
    metadata_path = input_data / "metadata.tsv"

    vcf_dir = input_data / "vcf"
    vcf_dir.mkdir(exist_ok=True)

    metadata = pd.read_csv(metadata_path, sep="\t")

    host_sequences = collect_host_sequences(
        metadata_path = metadata_path,
        outbreak_fasta_path = outbreak_fasta_path
    )

    references = read_fasta(fasta_path)


    # --- generate VCF per host ---
    for host, seqs_with_freqs in host_sequences.items():

        reference = references[host]

        if not seqs_with_freqs:
            raise RuntimeError(f"No sequences found for {host}")

        variants = call_variants(reference, seqs_with_freqs)

        vcf_path = vcf_dir / f"{host}.vcf"

        write_lofreq_vcf(
            filename=vcf_path,
            reference=reference,
            variants=variants,
            sample_name=host,
        )

        print(f"VCF written: {vcf_path}", flush=True)


def main(input_root):

    base_dir = Path(input_root).resolve()

    if not base_dir.exists():
        sys.exit(f"ERROR: directory does not exist: {base_dir}")

    print(f"Processing outbreaks are in {base_dir}")

    for outbreak_folder in (base_dir.iterdir()):

        create_metadata(outbreak_folder)

        get_vcf_files(outbreak_folder)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(
            "Usage:\n"
            "  python preprocess_juniper.py /path/to/test_sim"
        )

    main(sys.argv[1])