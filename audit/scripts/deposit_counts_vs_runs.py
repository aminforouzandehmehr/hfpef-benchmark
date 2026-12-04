"""
Do the deposited GEO counts of a library contain ALL of its sequencing runs, or only one?

IDEA: for every library, divide the total of the deposited counts by the number of read pairs summed over all its runs.
      If the counts include every run, the ratio is about 0.86 to 0.89 for all libraries.
      If a flagged library's counts came from its second run only, its ratio would be near 1.8.

HOW TO RUN (from the repository root)
  python3 deposit_counts_vs_runs.py inputs/filereport.tsv series_matrix.txt
    filereport.tsv    : ENA file report (run accessions, GEO sample accession, read pairs per run)
    series_matrix.txt : GEO series matrix of GSE194151 (sample names and GEO accessions)
  It reads data/external/GSE194151_counts.txt.gz (the deposited kallisto counts).
"""
import sys
import gzip
import csv
import statistics

report_file, series_matrix_file = sys.argv[1], sys.argv[2]
FLAGGED = {"Y1", "Y2", "Y3", "Y4", "Y5", "Y6", "Y10", "Y11", "Y12", "Y13", "Y14", "Y16"}   # the 12 libraries flagged by R/25

# ---- 1. total deposited counts of each library (sum of its column)
total_counts = {}
with gzip.open("data/external/GSE194151_counts.txt.gz", "rt") as handle:
    rows = csv.reader(handle, delimiter="\t")
    header = next(rows)
    for row in rows:
        for column in range(1, len(header)):
            try:
                total_counts[header[column]] = total_counts.get(header[column], 0.0) + float(row[column])
            except ValueError:
                pass            # a missing value

# ---- 2. sample name of each GEO accession (for example GSM5829535 -> Y6)
lines = open(series_matrix_file).read().splitlines()
titles = [l for l in lines if l.startswith("!Sample_title")][0].split("\t")[1:]
accessions = [l for l in lines if l.startswith("!Sample_geo_accession")][0].split("\t")[1:]
sample_of = {}
for accession, title in zip(accessions, titles):
    sample_of[accession.strip('"')] = title.strip('"').replace("C57BL/6J_", "")

# ---- 3. read pairs of every run of every sample
runs_of = {}
for row in csv.DictReader(open(report_file), delimiter="\t"):
    sample = sample_of[row["sample_alias"]]
    runs_of.setdefault(sample, []).append((row["run_accession"], int(row["read_count"])))

# ---- 4. ratio per library, summarized by group
groups = {"flagged male": [], "unflagged male": [], "female": []}
for sample, runs in runs_of.items():
    runs.sort()
    all_pairs = sum(pairs for run, pairs in runs)
    second_run_pairs = runs[-1][1]
    group = "flagged male" if sample in FLAGGED else ("female" if sample.startswith("YF") else "unflagged male")
    groups[group].append((total_counts[sample] / all_pairs, total_counts[sample] / second_run_pairs))

for group, values in groups.items():
    ratios_all = [v[0] for v in values]
    line = (f"{group:15s} n={len(values):2d}  counts / read pairs of all runs: median {statistics.median(ratios_all):.3f}"
            f" (range {min(ratios_all):.3f} to {max(ratios_all):.3f})")
    if group == "flagged male":
        line += f"  |  counts / read pairs of the second run only: median {statistics.median(v[1] for v in values):.3f}"
    print(line)
