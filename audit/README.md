# Sequencing audit of GSE194151

This audit examined why 12 of the 16 male mouse libraries in GSE194151 had elevated liver RNA markers. The [run-level results](results/run_level_liver_vs_cardiac_reads.csv) cover 28 sequencing runs.

In each flagged library, 12.4–15.2% of sampled reads from the first run matched liver markers. In the companion run, 5.4–6.7% matched cardiac markers and fewer than 0.1% matched liver markers. “First” refers to the lower run accession. Both runs from the one female examined and the single runs from two unflagged males were enriched for cardiac markers. The [deposited counts](results/deposit_counts_vs_runs.txt) are consistent with both runs contributing to each flagged library. The public records do not establish the tissue of origin or explain the pairing.

## Reproduce the audit

The [inputs](inputs/) include the ENA run list and marker sequences for 14 liver and 17 cardiac genes. The audit examined the first 60,000 to 200,000 reads from mate 1 of each run. A read counted when it contained an exact 25-base match to a marker on either strand.

Use Python 3 and run the [scripts](scripts/) in this order. Each script gives its command and arguments at the top.

1. Use `fetch_runs.py` with the ENA file report and each run list to download the start of the read files. Create the output folders first.
2. Use `kmer_count.py` with `inputs/targets_clean.fasta` to count marker matches in each file.
3. Use `merge_run_results.py` with the uncompressed GSE194151 GEO series matrix and the ENA file report to combine the counts.
4. From the main repository folder, run `audit/scripts/deposit_counts_vs_runs.py` with the ENA file report and the uncompressed series matrix. This step also reads `data/external/GSE194151_counts.txt.gz` from the main analysis.
