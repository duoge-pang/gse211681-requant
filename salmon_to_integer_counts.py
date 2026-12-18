#!/usr/bin/env python3
"""Convert salmon quant.sf files to an integer gene-level counts matrix.

Requires the Ensembl GRCh37 cDNA FASTA used for the salmon index, and
optionally the matching GTF to add gene symbols.
"""
import argparse
import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path


def smart_open(path: Path):
    """Open plain text or gzipped text transparently."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open(encoding="utf-8", errors="replace")


def parse_tx2gene(fasta: Path) -> dict:
    """Map transcript -> gene from Ensembl cDNA FASTA headers.

    Supports two header styles:
      New: >ENSTxxx.1|ENSGxxx.1|...  (pipe-delimited, gene is field 2)
      Old (GRCh37): >ENSTxxx.1 ... gene:ENSGxxx.1 ... (space/kv-delimited)
    """
    tx2gene = {}
    kv_gene = re.compile(r'\bgene:(\S+)')
    with smart_open(fasta) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            hdr = line[1:].strip()
            if "|" in hdr:
                parts = hdr.split("|")
                tx = parts[0].split(".")[0]
                gene = parts[1].split(".")[0] if len(parts) > 1 else tx
            else:
                toks = hdr.split()
                tx = toks[0].split(".")[0]
                m = kv_gene.search(hdr)
                gene = m.group(1).split(".")[0] if m else tx
            tx2gene[tx] = gene
    return tx2gene


def parse_gene_symbols(gtf: Path) -> dict:
    """Map Ensembl gene_id -> gene_name from GTF attribute column (semicolon-delimited)."""
    sym = {}
    gid = re.compile(r'gene_id\s+"([^"]+)"')
    gname = re.compile(r'gene_name\s+"([^"]+)"')
    with smart_open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            a = gid.search(line)
            b = gname.search(line)
            if a and b:
                sym[a.group(1).split(".")[0]] = b.group(1)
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
