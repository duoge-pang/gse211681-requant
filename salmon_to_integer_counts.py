#!/usr/bin/env python3
"""Convert salmon quant.sf files to an integer gene-level counts matrix.

Requires the Ensembl GRCh37 cDNA FASTA used for the salmon index, and
optionally the matching GTF to add gene symbols.
"""
import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path


def parse_tx2gene(fasta: Path) -> dict:
    tx2gene = {}
    with fasta.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            parts = line[1:].strip().split("|")
            tx = parts[0].split(".")[0]
            gene = parts[1].split(".")[0] if len(parts) > 1 else tx
            tx2gene[tx] = gene
    return tx2gene


def parse_gene_symbols(gtf: Path) -> dict:
    sym = {}
    pat = re.compile(r'gene_id\s+"([^"]+)"[^>]*?gene_name\s+"([^"]+)"')
    with gtf.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            m = pat.search(line)
            if m:
                sym[m.group(1)] = m.group(2)
    return sym


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quants", default="quants")
    ap.add_argument("--cdna", required=True, help="Ensembl GRCh37 cdna FASTA used for index")
    ap.add_argument("--gtf", help="Optional Ensembl GRCh37 GTF for gene symbols")
    ap.add_argument("--out", default="GSE211681_salmon_integer_gene_counts.tsv")
    args = ap.parse_args()

    tx2gene = parse_tx2gene(Path(args.cdna))
    symbols = parse_gene_symbols(Path(args.gtf)) if args.gtf else {}
    quant_dirs = sorted(p for p in Path(args.quants).iterdir() if (p / "quant.sf").exists())
    if not quant_dirs:
        raise SystemExit("No quant.sf files found")

    counts = {}
    samples = []
    for q in quant_dirs:
        sample = q.name
        samples.append(sample)
        gene_counts = defaultdict(float)
        with (q / "quant.sf").open(encoding="utf-8") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for row in rd:
                tx = row["Name"].split(".")[0]
                gene = tx2gene.get(tx)
                if gene is None:
                    continue
                gene_counts[gene] += float(row["NumReads"])
        counts[sample] = {g: int(round(v)) for g, v in gene_counts.items()}

    genes = sorted(set().union(*[set(c) for c in counts.values()]))
    with Path(args.out).open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        header = ["gene_id"] + (["gene_symbol"] if symbols else []) + samples
        w.writerow(header)
        for g in genes:
            row = [g]
            if symbols:
                row.append(symbols.get(g, ""))
            row += [counts[s].get(g, 0) for s in samples]
            w.writerow(row)
    print(f"wrote {args.out}: {len(genes)} genes x {len(samples)} samples")


if __name__ == "__main__":
    main()
