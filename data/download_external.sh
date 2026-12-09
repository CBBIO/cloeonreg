#!/bin/bash
# External inputs that are not stored in the repository (public, large).
#  - CLODIP2 genome assembly GCA_902829235.1 (FASTA + GFF): needed only for read_processing/.
#  - Chromosome-level assembly proteins GCF_949628265.1 (ieCloDipt1.1): needed only for analysis/group16012/code/identity_matrix.py
#    (set CLOEON_REF_DIR to this folder).
# Usage: bash data/download_external.sh   (requires curl and unzip)
set -euo pipefail
cd "$(dirname "$0")"; mkdir -p genome reference
B=https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession
curl -L -o genome/GCA_902829235.1.zip "$B/GCA_902829235.1/download?include_annotation_type=GENOME_FASTA&include_annotation_type=GENOME_GFF"
unzip -o -j genome/GCA_902829235.1.zip "*/GCA_902829235.1_CLODIP2_genomic.fna" "*/genomic.gff" -d genome && mv -f genome/genomic.gff genome/GCA_902829235.1_CLODIP2_genomic.gff
curl -L -o reference/GCF_949628265.1.zip "$B/GCF_949628265.1/download?include_annotation_type=PROT_FASTA"
unzip -o -j reference/GCF_949628265.1.zip "*/protein.faa" -d reference && gzip -f reference/protein.faa && mv -f reference/protein.faa.gz reference/GCF_949628265.1_ieCloDipt1.1_protein.faa.gz
