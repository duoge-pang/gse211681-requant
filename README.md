# GSE211681 re-quantification

Re-quantify GSE211681 public SRA RNA-seq (32 paired-end samples) into an
integer gene-count matrix using salmon on GRCh37.

- Environment: GitHub Actions `ubuntu-latest` (native Linux)
- Tools: fastp 0.23.4, salmon 1.10.2 (conda-forge/bioconda via micromamba)
- Reference: Ensembl GRCh37 cDNA + GTF 87 (matches the GEO record's hg19)
- Output: `GSE211681_salmon_integer_gene_counts.tsv` (committed back to repo)

The workflow is triggered by pushing `.github/workflows/requant.yml`.
