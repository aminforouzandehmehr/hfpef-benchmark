"""
Put the read counts of all runs into one table (results/run_level_liver_vs_cardiac_reads.csv).

HOW TO RUN
  python3 merge_run_results.py series_matrix.txt inputs/filereport.tsv out.csv counts1.json counts2.json ...
    counts*.json : outputs of kmer_count.py
"""
import sys
import csv
import json

series_matrix_file, report_file, output_file = sys.argv[1], sys.argv[2], sys.argv[3]
json_files = sys.argv[4:]
FLAGGED = {"Y1", "Y2", "Y3", "Y4", "Y5", "Y6", "Y10", "Y11", "Y12", "Y13", "Y14", "Y16"}

# sample name and diet of each GEO accession
lines = open(series_matrix_file).read().splitlines()
titles = [l for l in lines if l.startswith("!Sample_title")][0].split("\t")[1:]
accessions = [l for l in lines if l.startswith("!Sample_geo_accession")][0].split("\t")[1:]
diets = [l for l in lines if l.startswith("!Sample_characteristics_ch1") and "diet:" in l][0].split("\t")[1:]
sample_of, diet_of = {}, {}
for accession, title, diet in zip(accessions, titles, diets):
    name = title.strip('"').replace("C57BL/6J_", "")
    sample_of[accession.strip('"')] = name
    diet_of[name] = "HFD+L-NAME" if "L-NAME" in diet else "control"

# runs of each sample, in accession order: the lower accession is called the first run
runs_of, sample_of_run = {}, {}
for row in csv.DictReader(open(report_file), delimiter="\t"):
    sample = sample_of[row["sample_alias"]]
    runs_of.setdefault(sample, []).append(row["run_accession"])
    sample_of_run[row["run_accession"]] = sample
for runs in runs_of.values():
    runs.sort()

table = []
for json_file in json_files:
    for file_name, result in json.load(open(json_file)).items():
        run = file_name.split("_")[0]                      # file names start with the run accession
        sample = sample_of_run[run]
        n_runs = len(runs_of[sample])
        if n_runs == 1:
            order = "only run"
        else:
            order = "first run" if runs_of[sample].index(run) == 0 else "second run"
        if sample in FLAGGED:
            group = "flagged male"
        else:
            group = "female" if sample.startswith("YF") else "unflagged male"
        table.append([sample, diet_of[sample], group, run, order, result["reads"],
                      round(result["liver_pct"], 3), round(result["heart_pct"], 3),
                      round(100 * result["alb"] / result["reads"], 3), round(100 * result["myh6"] / result["reads"], 3)])

table.sort(key=lambda row: (row[2], row[0], row[4]))
with open(output_file, "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["library", "diet", "group", "run", "run_order", "reads_examined_mate1", "pct_reads_matching_liver_targets",
                     "pct_reads_matching_cardiac_targets", "pct_reads_Alb", "pct_reads_Myh6"])
    writer.writerows(table)
print(len(table), "runs written to", output_file)
