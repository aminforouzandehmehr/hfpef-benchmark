"""
Download the START of selected sequencing runs from the European Nucleotide Archive (ENA).

WHY: to look at what kind of RNA a run contains we do not need the whole file (about 1 GB per run).
     The first 60,000 to 200,000 reads are enough, so we ask the server for the first few megabytes only.

HOW TO RUN
  python3 fetch_runs.py inputs/filereport.tsv runs.tsv output_folder 65000
    filereport.tsv : ENA file report of the project (inputs/filereport.tsv), gives the download address of every run
    runs.tsv       : one run per line, two tab separated columns: sample name, run accession (for example Y6  SRR17691685)
    output_folder  : an empty folder for the partial files
    65000          : number of reads wanted per run

GOOD MANNERS TOWARD THE SERVER
  One download at a time, a pause between downloads, and a long wait after a "403" answer
  (the server refuses clients that ask too fast). A broken download is continued where it stopped.
"""
import sys
import os
import csv
import math
import time
import subprocess

report_file, run_list_file, output_folder, reads_wanted = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])

# ---------------------------------------------------------------- what to download
report = {}
for row in csv.DictReader(open(report_file), delimiter="\t"):
    report[row["run_accession"]] = row

downloads = []   # list of (sample, run, web address, number of bytes wanted)
for line in open(run_list_file):
    sample, run = line.rstrip("\n").split("\t")[:2]
    row = report[run]
    file_size = int(row["fastq_bytes"].split(";")[0])        # size of the mate 1 file
    total_reads = int(row["read_count"])
    bytes_per_read = file_size / total_reads
    bytes_wanted = math.ceil(reads_wanted * bytes_per_read * 1.15) + 4096   # 15% extra so that we surely get enough reads
    address = "https://" + row["fastq_ftp"].split(";")[0]
    downloads.append((sample, run, address, min(file_size, bytes_wanted)))


# ---------------------------------------------------------------- download one file
def size_of(path):
    """Size of a file in bytes (0 if it does not exist yet)."""
    return os.path.getsize(path) if os.path.exists(path) else 0


def append_file(source, target):
    """Add the content of one file to the end of another."""
    with open(target, "ab") as out, open(source, "rb") as piece:
        out.write(piece.read())


def download(address, path, bytes_wanted):
    """Download the first bytes_wanted bytes, continuing from what is already in `path`. Up to 5 attempts."""
    for attempt in range(1, 6):
        have = size_of(path)
        if have >= bytes_wanted:
            return "ok"
        piece = path + ".piece"
        # -r asks for a byte range; --speed-limit/--speed-time stop a download that has stalled
        result = subprocess.run(
            ["curl", "-sS", "-m", "900", "--speed-limit", "2000", "--speed-time", "30",
             "-r", f"{have}-{bytes_wanted - 1}", "-o", piece, "-w", "%{http_code}", address],
            capture_output=True, text=True)
        status = result.stdout.strip()
        if os.path.exists(piece):
            if status in ("206", ""):          # 206 = partial content delivered (also keep what arrived of a cut off transfer)
                append_file(piece, path)
            os.remove(piece)
        if status != "206":
            print(f"  attempt {attempt}: server answered '{status or 'nothing'}'", flush=True)
            time.sleep(180 if status == "403" else 30)
        time.sleep(8)
    return "ok" if size_of(path) >= bytes_wanted else "incomplete"


# ---------------------------------------------------------------- main loop
for sample, run, address, bytes_wanted in downloads:
    print(f"{sample} {run}: about {bytes_wanted / 1e6:.1f} MB", flush=True)
    print("  ->", download(address, f"{output_folder}/{run}_1.part.fastq.gz", bytes_wanted), flush=True)
    time.sleep(12)
print("done")
