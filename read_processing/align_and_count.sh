#!/bin/bash
# Reads -> gene count matrix for PRJEB69285 (this study): 20 libraries x 2 lanes = 40 paired-end lane runs (Illumina NovaSeq 6000).
# Rsubread: buildindex on the CLODIP2 genome (GCA_902829235.1), align(type = "rna") paired-end, one BAM per lane run; featureCounts with
# the settings of the published matrix (GFF "gene" features, ID attribute, meta-features, read pairs, no multi-mapping reads, unstranded).
# The two lanes of each library are summed in DESeq2 (collapseReplicates; analysis/differential_expression).
# Checked 9 Dec 2026 against data/rnaseq_input/counts_genes.csv (Rsubread 2.24.0: per-sample totals within 0.1-0.4%, r >= 0.998; DESeq2
# recovers 93-100% of the published DE genes; analysis/count_reproduction). The paper used Rsubread 2.4.0 (control_rsubread240.sh).
# Usage: bash fetch.sh (reads), bash ../data/download_external.sh (genome), then
#        D=<workdir containing fastq/> G=<repo>/data/genome T=<threads> bash align_and_count.sh
set -euo pipefail
D=${D:?set D}; G=${G:?set G}; T=${T:-8}
mkdir -p $D/rsubread $D/counts
D=$D G=$G T=$T Rscript - <<'REOF'
suppressMessages(library(Rsubread)); cat("Rsubread", as.character(packageVersion("Rsubread")), "\n")
D <- Sys.getenv("D"); G <- Sys.getenv("G"); T <- as.integer(Sys.getenv("T")); idx <- file.path(D, "rsubread/CLODIP2")
fna <- file.path(G, "GCA_902829235.1_CLODIP2_genomic.fna"); gff <- file.path(G, "GCA_902829235.1_CLODIP2_genomic.gff")
if (!file.exists(paste0(idx, ".00.b.array"))) buildindex(basename = idx, reference = fna)
r1 <- sort(Sys.glob(file.path(D, "fastq/*_1.fastq.gz"))); r2 <- sub("_1.fastq.gz$", "_2.fastq.gz", r1)
stopifnot(length(r1) == 40, all(file.exists(r2)))
bam <- file.path(D, "rsubread", sub("_1.fastq.gz$", "_1.BAM", basename(r1)))     # BAM names = column names of the published matrix
todo <- !file.exists(bam)
if (any(todo)) align(index = idx, readfile1 = r1[todo], readfile2 = r2[todo], output_file = bam[todo], type = "rna", nthreads = T)
fc <- featureCounts(bam, annot.ext = gff, isGTFAnnotationFile = TRUE, GTF.featureType = "gene", GTF.attrType = "ID",
                    useMetaFeatures = TRUE, isPairedEnd = TRUE, countMultiMappingReads = FALSE, nthreads = T)
colnames(fc$counts) <- basename(bam)
write.csv(fc$counts, file.path(D, "counts/counts_genes.csv"))                     # same layout as data/rnaseq_input/counts_genes.csv
write.table(fc$stat, file.path(D, "counts/counts_genes.summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
REOF
