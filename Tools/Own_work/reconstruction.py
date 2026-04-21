import pandas as pd
# from itertools import product
# import math
from collections import defaultdict
from pathlib import Path
# from scipy import stats
import numpy as np
from scipy.stats import truncnorm
# import matplotlib.pyplot as plt
# import re
# import networkx as nx
# import itertools
# import random
from Bio import SeqIO

# from matplotlib.collections import LineCollection
# from matplotlib.colors import LogNorm
import argparse

def get_haplotypes_from_fasta(fasta_path):
    haplotypes = defaultdict(list)

    for record in SeqIO.parse(fasta_path, "fasta"):
        seq = str(record.seq).upper()
        id = record.id

        rest, frequency = id.split("_freq")
        host_id = int((rest.split("_")[0]).split("ost")[-1])

        haplotypes[host_id].append((seq, float(frequency)))

    return haplotypes

def overlaps(h1_id, h2_id, t_map):
    # Get intervals; handle potential missing keys if necessary
    s1, _, e1 = t_map[h1_id]
    s2, _, e2 = t_map[h2_id]
    return max(s1, s2) < min(e1, e2)

def potential_infectors(inf_intervals):

    potential_links = defaultdict(list)

    for h in inf_intervals.keys():
        if inf_intervals[h][0] == 0:
            potential_links[h] = None
            continue
        for other in inf_intervals.keys():
            if h != other and overlaps(h, other, inf_intervals) and inf_intervals[h][0] > inf_intervals[other][0]:
                potential_links[h].append(other)

    return potential_links

def get_metadata(outbreak_folder):

    n = (outbreak_folder.name).split("break")[-1]

    sample_data = outbreak_folder / f"sample_data_{n}.csv"
    epi_data = outbreak_folder / f"epidata_{n}.csv"

    sample_data = pd.read_csv(sample_data)
    epi_data = pd.read_csv(epi_data)

    sample_map = dict(zip(sample_data['pID'], sample_data['sampletimes']))

        # Get infection intervals
    inf_intervals = {
        int(row['inf.ID']): (int(row['inf.times']), sample_map.get(row['inf.ID']), int(row['rec.times']))
        for _, row in epi_data.iterrows()
    }

    return inf_intervals

def analysis_amount_variants(haplotypes, inf_intervals):

    pot_inf = potential_infectors(inf_intervals)

    links = defaultdict(lambda:defaultdict(list))

    final_links = set()

    for host, infectors in pot_inf.items():
        if infectors is None:
            final_links.add((None, int(host)))
            continue
        if len(infectors) == 1:
            final_links.add((int(infectors[0]), int(host)))
            continue

        host_haps = haplotypes[host]

        for infector in infectors:
            infector_haps = haplotypes[infector]

            for host_hap in host_haps:
                for infector_hap in infector_haps:
                    if host_hap[0] == infector_hap[0]:
                        links[host][infector].append((host_hap[1], infector_hap[1]))

    for host, infector_dict in links.items():

        best_infector = None
        best_n_shared = -1
        best_freq_score = -1

        for infector, freq_pairs in infector_dict.items():

            n_shared = len(freq_pairs)

            # Compute mean overlap frequency
            if n_shared > 0:
                mean_freq = np.mean([(fh + fi) / 2 for fh, fi in freq_pairs])
            else:
                mean_freq = 0

            # Selection logic
            if n_shared > best_n_shared:
                best_infector = infector
                best_n_shared = n_shared
                best_freq_score = mean_freq

            elif n_shared == best_n_shared:
                if mean_freq < best_freq_score:
                    best_infector = infector
                    best_freq_score = mean_freq

        if best_infector is not None:
            final_links.add((int(best_infector), int(host)))

    return final_links

def analysis_overlapping_frequency(haplotypes, inf_intervals):
    # Bayesian framework for transmission likelihood based on mean change in allelic frequency (θ)
    # θ = mean absolute difference in frequencies for shared haplotypes
    # P(θ|T) and P(θ) are fitted to truncated normal distributions from known transmission/non-transmission pairs
    # Here, using example fitted parameters - replace with actual fitted values from R fitdist

    # Example fitted parameters for P(θ|T) - transmission pairs
    a_T, b_T, loc_T, scale_T = 0, np.inf, 0.0, 0.1  # mean ~0, small variance
    P_theta_T = truncnorm(a_T, b_T, loc=loc_T, scale=scale_T)

    # Example fitted parameters for P(θ) - all potential pairs (non-transmission prior)
    a_all, b_all, loc_all, scale_all = 0, np.inf, 0.3, 0.2  # higher mean
    P_theta = truncnorm(a_all, b_all, loc=loc_all, scale=scale_all)

    P_T = 0.5  # prior probability of transmission

    pot_inf = potential_infectors(inf_intervals)
    links = defaultdict(lambda: defaultdict(list))
    final_links = set()

    for host, infectors in pot_inf.items():
        if infectors is None:
            final_links.add((None, int(host)))
            continue
        if len(infectors) == 1:
            final_links.add((int(infectors[0]), int(host)))
            continue

        host_haps = haplotypes[host]

        for infector in infectors:
            infector_haps = haplotypes[infector]
            for host_hap, host_freq in host_haps:
                for inf_hap, inf_freq in infector_haps:
                    if host_hap == inf_hap:
                        links[host][infector].append((host_freq, inf_freq))

        best_infector = None
        best_p_T_given_theta = -1

        for infector, freq_pairs in links[host].items():
            if freq_pairs:
                # Compute θ: mean change in allelic frequency
                theta = np.mean([abs(fh - fi) for fh, fi in freq_pairs])
                p_theta_T = P_theta_T.pdf(theta)
                p_theta = P_theta.pdf(theta)
                if p_theta > 0:
                    p_T_given_theta = (P_T * p_theta_T) / p_theta
                else:
                    p_T_given_theta = 0
            else:
                p_T_given_theta = 0

            if p_T_given_theta > best_p_T_given_theta:
                best_p_T_given_theta = p_T_given_theta
                best_infector = infector

        if best_infector is not None:
            final_links.add((int(best_infector), int(host)))

    return final_links


def write_output(output_dir, links, outbreak_name):

    print("Results for outbreak")

    output_dir.mkdir(parents=True, exist_ok=True)

    df = pd.DataFrame(list(links), columns=["infector", "host"])

    # Force integer type (nullable)
    df["infector"] = pd.to_numeric(df["infector"], errors="coerce").astype("Int64")
    df["host"] = pd.to_numeric(df["host"], errors="coerce").astype("Int64")

    output_file = output_dir / f"{outbreak_name}_links.csv"
    df.to_csv(output_file, index=False)

def main(input_dir, output_dir):
    input_dir = Path(input_dir)
    output_dir = Path(output_dir) / "reconstruction_results"

    for outbreak_folder in input_dir.iterdir():
        if outbreak_folder.is_dir():
            print(f"Processing {outbreak_folder.name}...")

            name = outbreak_folder.name

            inf_intervals = get_metadata(outbreak_folder)

            outbreak_fasta = outbreak_folder / f"outbreak_{name.split('break')[-1]}.fasta"
            haplotypes = get_haplotypes_from_fasta(outbreak_fasta)

            # links = analysis_amount_variants(haplotypes, inf_intervals)
            links = analysis_overlapping_frequency(haplotypes, inf_intervals)

            write_output(output_dir, links, outbreak_folder.name)


if __name__ == "__main__":

    parser = argparse.ArgumentParser(description="Process outbreak FASTA files")

    parser.add_argument("-i", "--input", required=True,
                        help="Input directory containing outbreak folders")

    parser.add_argument("-o", "--output", required=True,
                        help="Output directory")

    args = parser.parse_args()

    main(
        args.input,
        args.output
    )
