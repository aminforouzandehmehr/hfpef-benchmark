"""
Count reads that look like liver RNA or like heart RNA in the start of a FASTQ file.

WHAT IT DOES
  1. Reads a FASTA file with mRNA sequences of liver specific genes and cardiac genes.
  2. Cuts every sequence (and its reverse complement) into pieces of 25 bases ("25-mers").
  3. For each read, checks whether any 25 base piece of the read is in that list.
     A read that matches is counted for the gene (and for the group, liver or heart).

HOW TO RUN
  python3 kmer_count.py targets.fasta 200000 results.json reads1.fastq.gz reads2.fastq.gz
    targets.fasta : sequences, header format ">group|gene|description" with group = liver or heart
    200000        : number of reads to examine in each file
    results.json  : output file
    reads*.fastq.gz : FASTQ files; partly downloaded files are fine (reading stops at the last complete read)
"""
import sys
import json
import zlib
from collections import Counter

K = 25   # length of the pieces that are compared

# ---------------------------------------------------------------- inputs
fasta_file = sys.argv[1]
max_reads = int(sys.argv[2])
output_file = sys.argv[3]
fastq_files = sys.argv[4:]


# ---------------------------------------------------------------- helpers
def reverse_complement(seq):
    """Return the reverse complement of a DNA sequence."""
    pairs = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
    return "".join(pairs[base] for base in reversed(seq))


def read_fasta(path):
    """Return a list of (group, gene, sequence) from the target FASTA file."""
    records = []
    for block in open(path).read().split(">")[1:]:
        lines = block.split("\n")
        group, gene = lines[0].split("|")[:2]
        sequence = "".join(lines[1:])
        records.append((group, gene, sequence))
    return records


def build_kmer_table(records):
    """Map every 25-mer of every target (both strands) to its gene.
    A 25-mer that occurs in two different genes is dropped, so that no read is counted for the wrong gene."""
    gene_of_kmer = {}
    shared = set()
    for group, gene, sequence in records:
        for strand in (sequence, reverse_complement(sequence)):
            for start in range(len(strand) - K + 1):
                kmer = strand[start:start + K]
                if "N" in kmer:
                    continue
                if kmer in gene_of_kmer and gene_of_kmer[kmer] != gene:
                    shared.add(kmer)
                else:
                    gene_of_kmer[kmer] = gene
    for kmer in shared:
        del gene_of_kmer[kmer]
    return gene_of_kmer, len(shared)


def read_sequences(path):
    """Yield (sequence, quality) for each complete read of a gzipped FASTQ file.
    The file may be cut off in the middle (we downloaded only the start), so we decompress piece by piece."""
    decompressor = zlib.decompressobj(31)      # 31 = gzip format
    text = b""
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(1 << 20)       # 1 MB at a time
            if not chunk:
                break
            try:
                text += decompressor.decompress(chunk)
            except zlib.error:
                break
            lines = text.split(b"\n")
            text = lines.pop()                 # the last line may be incomplete; keep it for the next round
            usable = len(lines) - len(lines) % 4
            for i in range(0, usable, 4):      # a FASTQ read has 4 lines: name, sequence, "+", quality
                yield lines[i + 1].decode(), lines[i + 3].decode()
            text = b"\n".join(lines[usable:] + [text])


# ---------------------------------------------------------------- main
records = read_fasta(fasta_file)
group_of_gene = {gene: group for group, gene, sequence in records}
gene_of_kmer, n_shared = build_kmer_table(records)
print(f"target 25-mers: {len(gene_of_kmer):,} (dropped {n_shared:,} shared by two genes)")

results = {}
for path in fastq_files:
    reads_seen = 0
    hits_per_gene = Counter()
    for sequence, quality in read_sequences(path):
        reads_seen += 1
        # look for any 25-mer of the read in the table; the first match counts for this read
        for start in range(len(sequence) - K + 1):
            gene = gene_of_kmer.get(sequence[start:start + K])
            if gene is not None:
                hits_per_gene[gene] += 1
                break
        if reads_seen >= max_reads:
            break

    liver_reads = sum(n for gene, n in hits_per_gene.items() if group_of_gene[gene] == "liver")
    heart_reads = sum(n for gene, n in hits_per_gene.items() if group_of_gene[gene] == "heart")
    name = path.split("/")[-1]
    results[name] = {
        "reads": reads_seen,
        "liver_reads": liver_reads,
        "heart_reads": heart_reads,
        "alb": hits_per_gene["Alb"],
        "myh6": hits_per_gene["Myh6"],
        "liver_pct": 100 * liver_reads / reads_seen,
        "heart_pct": 100 * heart_reads / reads_seen,
        "gene_hits": dict(hits_per_gene),
    }
    print(f"{name}: {reads_seen:,} reads | liver {results[name]['liver_pct']:.2f}% | heart {results[name]['heart_pct']:.2f}%"
          f" | Alb {hits_per_gene['Alb']:,} | Myh6 {hits_per_gene['Myh6']:,}")

json.dump(results, open(output_file, "w"), indent=1)
