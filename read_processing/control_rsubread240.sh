#!/bin/bash
# Control: does Rsubread 2.4.0 (the version in the paper) reproduce data/rnaseq_input/counts_genes.csv exactly?
# Same reads; index rebuilt with 2.4.0; align as in align.sh; featureCounts with the settings of the published matrix
# (GFF gene / ID, meta-features, read pairs, no multi-mapping). 24 threads (valkyrie is shared). Markers in rsubread240/control.log:
# CONTROL_DONE / CONTROL_FAILED.
set -uo pipefail
D=~/cloeon_prjeb69285; O=$D/rsubread240; G=~/cloeon_prjna1077402/genome/ncbi_dataset/data/GCA_902829235.1
export MAMBA_ROOT_PREFIX=~/micromamba; eval "$(~/bin/micromamba shell hook -s bash)"
micromamba env list | grep -q rsubread240 || micromamba create -y -n rsubread240 -c conda-forge -c bioconda "bioconductor-rsubread=2.4.0" || { echo "CONTROL_FAILED: env"; exit 1; }
micromamba activate rsubread240
D=$D O=$O G=$G Rscript - <<'REOF' || { echo "CONTROL_FAILED: R"; exit 1; }
suppressMessages(library(Rsubread)); cat("Rsubread", as.character(packageVersion("Rsubread")), "\n")
D <- Sys.getenv("D"); O <- Sys.getenv("O"); G <- Sys.getenv("G"); idx <- file.path(O, "CLODIP2_240")
if (!file.exists(paste0(idx, ".00.b.array"))) buildindex(basename = idx, reference = file.path(G, "GCA_902829235.1_CLODIP2_genomic.fna"))
r1 <- sort(Sys.glob(file.path(D, "fastq/*_1.fastq.gz"))); r2 <- sub("_1.fastq.gz$", "_2.fastq.gz", r1)
bam <- file.path(O, sub("_1.fastq.gz$", "_1.BAM", basename(r1))); todo <- !file.exists(bam)
if (any(todo)) align(index = idx, readfile1 = r1[todo], readfile2 = r2[todo], output_file = bam[todo], nthreads = 24)
fc <- featureCounts(bam, annot.ext = file.path(G, "genomic.gff"), isGTFAnnotationFile = TRUE, GTF.attrType = "ID", useMetaFeatures = TRUE,
                    GTF.featureType = "gene", countMultiMappingReads = FALSE, isPairedEnd = TRUE, nthreads = 24)
write.table(data.frame(gene = rownames(fc$counts), fc$counts, check.names = FALSE), file.path(O, "counts_gff_gene_pe_nomulti_rsubread240.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(fc$stat, file.path(O, "summary_rsubread240.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
REOF
echo CONTROL_DONE
