#!/usr/bin/env python3

from pathlib import Path
from collections import defaultdict
from Bio import SeqIO
import numpy as np
from itertools import combinations
import time
import sys

# --- input argument ---
if len(sys.argv) < 2:
    print("Usage: python nucleotide_diversity.py <SIM_DIR>")
    sys.exit(1)

path = sys.argv[1]
main_directory = Path(path)

print(f"Using simulation directory: {main_directory}")


# --- SETTINGS ---
# muts = ["1e_03", "5e_04", "1e_04", "5e_05", "1e_05", "5e_06", "1e_06"]
muts = [3, 4, 5, 6]
bots = [1, 2, 5, 10, 20, 50]

# --- START TIMER ---
start_time = time.time()

main_directory = Path(path)

pi_per_outbreak = defaultdict(list)

for m in muts:
    for b in bots:
            
        if b == 10:
            sim_dir = main_directory / f"mut_5/sim_2_1e_0{m}"
        else:
            sim_dir = main_directory / f"bot_{m}/bot_size_{b}"

        if not sim_dir.exists():
            print(f"[SKIP] {sim_dir} does not exist")
            continue

        print(f"\n=== Processing {sim_dir.name} ===")

        for outbreak_dir in sorted(sim_dir.iterdir()):
            if not outbreak_dir.is_dir():
                continue

            outbreak_pi_values = []

            for file in outbreak_dir.iterdir():
                if "outbreak" not in file.name:
                    continue

                hosts = defaultdict(list)

                for record in SeqIO.parse(file, "fasta"):
                    title = record.id
                    seq = str(record.seq)

                    host = title.split("_")[0]
                    _, freq = title.split("freq")
                    freq = float(freq)

                    hosts[host].append((seq, freq))

                for host, hap_data in hosts.items():

                    n = len(hap_data)
                    if n < 2:
                        continue

                    # normalize frequencies
                    total_freq = sum(f for _, f in hap_data)
                    hap_data = [(seq, f / total_freq) for seq, f in hap_data]

                    # convert sequences once (speed-up)
                    seq_arrays = [
                        (np.frombuffer(seq.encode(), dtype='S1'), f)
                        for seq, f in hap_data
                    ]

                    pi_sum = 0.0

                    for (arr_i, f_i), (arr_j, f_j) in combinations(seq_arrays, 2):
                        diff = np.mean(arr_i != arr_j)
                        pi_sum += 2 * f_i * f_j * diff

                    pi_host = (n / (n - 1)) * pi_sum
                    outbreak_pi_values.append(pi_host)

            if outbreak_pi_values:
                pi_per_outbreak[(m, b)].append(np.mean(outbreak_pi_values))

# --- FINAL OUTPUT ---
print("\n=== Results (mutation, bottleneck) ===")
for key, vals in sorted(pi_per_outbreak.items()):
    m, b = key
    print(f"(mut={m}, bot={b}): mean={np.mean(vals):.6f}, std={np.std(vals):.6f}")

print("\nTotal runtime:", time.time() - start_time, "seconds")
