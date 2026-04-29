import sys
import re
import shutil
import argparse
import random
from collections import defaultdict
from pathlib import Path
from Bio import SeqIO
import numpy as np


def mutate_base(base, nucleotides):
    choices = [n for n in nucleotides if n != base]
    return random.choice(choices)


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


def freq_noise(fasta_path, output_path, k):

    hosts = defaultdict(list)

    for record in SeqIO.parse(fasta_path, "fasta"):

        seq = str(record.seq).upper()
        id = record.id
        host = record.id.split("_")[0]
        freq = float(id.split("freq")[-1])

        hosts[host].append((seq, freq, id))


    for host, records in hosts.items():
        freqs = np.array([fr for _, fr, _ in records])
        alphas = freqs * k
        noise_freqs = np.random.dirichlet(alphas)

        if host == 'host1':
            print(f"The old freqs were {freqs} \nThe new {noise_freqs}")
            print(100*(freqs - noise_freqs)/freqs)

        new_records = []

        for (seq, _, old_id), new_freq in zip(records, noise_freqs):

            new_freq = round(new_freq, 15)

            new_id = re.sub(
                r"freq[0-9\.eE+-]+",
                f"freq{new_freq:.15f}",
                old_id
            )

            new_records.append((seq, new_freq, new_id))

        hosts[host] = new_records


    with open(output_path, "w") as f:
        for host, records in hosts.items():
            for seq, freq, new_id in records:
                f.write(f">{new_id}\n{seq}\n")


def add_false_haplotypes(input_path, output_path, r):

    hosts = defaultdict(list)

    for record in SeqIO.parse(input_path, "fasta"):

        seq = str(record.seq).upper()
        id = record.id
        host = record.id.split("_")[0]
        freq = float(id.split("freq")[-1])

        hosts[host].append((seq, freq, id))

    l_windows = 2500
    length_g = len(seq)
    n_windows = length_g//l_windows + 1

    for host, records in hosts.items():
        new_seq = ""
        new_freq = []
        full_seqs = [seq for seq, _, _ in records]

        for w in range(n_windows):
            begin = w*l_windows
            end = w*l_windows + l_windows
            if end > length_g:
                end = length_g

            seqs = [seq[begin:end] for seq, _, _ in records]
            freqs = [f for _, f, _ in records]

            rand_i = np.random.choice(np.arange(len(seqs)), p=freqs)

            new_seq += seqs[rand_i]
            new_freq.append(freqs[rand_i])

        new_freq = r*np.mean(new_freq)

        if new_seq not in full_seqs:

            print(f"A new seq is founded! With freq {new_freq}")
            if len(new_seq) != length_g:
                print(f"Sequence is not normal length, it's {len(new_seq)}")

            new_id = f"{host}_genotype0_freq{new_freq}"
            records.append((new_seq, new_freq, new_id))
            
            total_freq = sum(f for _, f, _ in records)

            norm_records = []
            for seq, freq, original_id in records:
                norm_f = freq / total_freq

                new_id = re.sub(
                    r"freq[0-9\.eE+-]+",
                    f"freq{norm_f:.15f}",
                    original_id
                )

                norm_records.append((seq, norm_f, new_id))

            hosts[host] = norm_records


    with open(output_path, "w") as f:
        for host, records in hosts.items():
            for seq, _, updated_id in records:
                f.write(f">{updated_id}\n{seq}\n")


def sim_sequencing_erros(input_path, output_path, error_rate):

    hosts = defaultdict(list)
    nucs = ["A", "C", "G", "T"]
    t = 0
    alpha = 10
    f_min = 1/3000

    for record in SeqIO.parse(input_path, "fasta"):

        seq = str(record.seq).upper()
        id = record.id
        host = record.id.split("_")[0]
        freq = float(id.split("freq")[-1])

        seq_error_rate = error_rate*(1+alpha*np.sqrt(f_min/freq))
        seq_error_rate = error_rate
        seq_list = list(seq)

        for i, nuc in enumerate(seq_list):
            if np.random.rand() < seq_error_rate:
                seq_list[i] = mutate_base(nuc, nucs)
                t += 1

        new_seq = "".join(seq_list)

        hosts[host].append((new_seq, freq, id))

    with open(output_path, "w") as f:
        for host, records in hosts.items():
            for seq, _, id in records:
                f.write(f">{id}\n{seq}\n")

    print(f"The total muts per hosts are {t/len(hosts)}")


def main(input_root, output_root, threshold, copy_data, k_noise, r, err):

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

        if r > 0:
            add_false_haplotypes(input_fasta, output_fasta, r)
            input_fasta = output_fasta

        if k_noise > 0:
            freq_noise(input_fasta, output_fasta, k_noise)
            input_fasta = output_fasta

        if err > 0:
            sim_sequencing_erros(input_fasta, output_fasta, err)
            input_fasta = output_fasta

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

    parser = argparse.ArgumentParser(description="Process outbreak FASTA files")

    parser.add_argument("-i", "--input", required=True,
                        help="Input directory containing outbreak folders")

    parser.add_argument("-o", "--output", required=True,
                        help="Output directory")

    parser.add_argument("-t", "--threshold", type=float, required=True,
                        help="Frequency threshold")

    parser.add_argument("-k", "--k_noise", type=float, default=0.0,
                        help="Frequency noise parameter")

    parser.add_argument("-r", "--r_noise", type=float, default=0.0,
                        help="False haplotype base frequency")

    parser.add_argument("-c", "--copy", action="store_true",
                        help="Copy metadata files")

    parser.add_argument("-e", "--error", type=float, required=True,
                        help="Sequencing error rate")

    args = parser.parse_args()

    main(
        args.input,
        args.output,
        args.threshold,
        args.copy,
        args.k_noise,
        args.r_noise,
        args.error
    )
