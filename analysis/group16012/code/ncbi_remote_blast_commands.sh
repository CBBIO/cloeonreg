#!/bin/bash
# Remote BLASTP searches run on 5-6 Dec 2026 (recorded from the session log). Run from revised_2026-12-02/.
# 1. Methuselah-like group 16012 vs NCBI RefSeq insect proteins, excluding C. dipterum (txid197152)
blastp -remote -db refseq_protein -query analysis/group16012/data/group16012_longest_isoforms.faa \
  -entrez_query 'Insecta[ORGN] NOT txid197152[ORGN]' -evalue 1e-10 -max_target_seqs 50 \
  -outfmt '6 qseqid sacc pident length qlen slen evalue bitscore staxids sscinames stitle' \
  -out analysis/group16012/results/remote_refseq_insecta.tsv
# 2. Nine GO-driving Yellow/MRJP-like (group 16172) proteins, same search
blastp -remote -db refseq_protein -query analysis/supp_fig_s7/ncbi_search/yellow_nine_queries.faa \
  -entrez_query 'Insecta[ORGN] NOT txid197152[ORGN]' -evalue 1e-10 -max_target_seqs 50 \
  -outfmt '6 qseqid sacc pident length qlen slen evalue bitscore staxids sscinames stitle' \
  -out analysis/supp_fig_s7/ncbi_search/yellow_refseq_insecta.tsv
# (A search of all of nr excluding C. dipterum, -max_target_seqs 100, failed at NCBI with a CPU-limit error; not used.)
