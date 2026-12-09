# Read processing (raw reads → gene counts)

| Script | Purpose |
|---|---|
| `fetch.sh` | Downloads the 80 FASTQ files of ENA PRJEB69285 (40 lane runs, `runs.tsv`) with MD5 verification. |
| `align_and_count.sh` | Rsubread index, paired-end alignment and featureCounts with the settings of the published matrix; writes `counts_genes.csv`. |
| `control_rsubread240.sh` | The same with Rsubread 2.4.0, the version used for the published matrix (reproducibility control). |

The published matrix is `data/rnaseq_input/counts_genes.csv`; `analysis/count_reproduction/README.md` compares it with a re-run of
`align_and_count.sh`. The downstream analysis starts from `data/rnaseq_input/` and does not require this step.
