# SwiftOrtho group 16012 (divergent Methuselah-like receptors), 6 Dec 2026

Members (CLODIP2): CD05949, CD06903, CD12318; all up-regulated at stage 1 (log2FC 2.5-3.9), early interaction (Supplementary Data 6).

## Old assembly (GCA_902829235.1): three different scaffolds
CD06903 CADEPI010000014.1:666,835-676,113 (-); CD12318 CADEPI010000045.1:205,192-219,857 (-); CD05949 CADEPI010000469.1:26,764-31,661 (-).
Group 7843 genes, by contrast, form clusters on shared scaffolds (52: CD10666/10671/10706; 173: CD00542/549/570; 492: CD00224/227/231).

## Chromosome-level assembly (GCF_949628265.1; blastp of all isoforms; results/new_assembly_best_hits.tsv, blastp_vs_GCF949628265.tsv)
| old gene | new gene | chromosome:position | identity / coverage | RefSeq product |
|---|---|---|---|---|
| CD12318 | LOC135945162 | X:19,066,328 | 94.6% / 100% | G-protein coupled receptor Mth-like |
| (CD12318, partial) | LOC135945372 | X:19,048,282 | 95.6% / 73% | G-protein coupled receptor Mth2-like (tandem copy, 18 kb upstream) |
| CD05949 | LOC135945717 | X:23,152,102 | 91.7% / 100% | uncharacterized protein |
| CD06903 | LOC135940267 | 3:25,017,412 | 95.0% / 82% | G-protein coupled receptor Mth-like |
- CD06903 is a fused gene model: residues outside the Mth-like match align at 99% to centromere protein S-like LOC135940661, 8 kb downstream
  (explains the UniProt name "Centromere protein S").
- No other new-assembly protein reaches >= 50% identity; the nearest other Mth-like genes are 26-31% identical.
- Neighbourhoods (results/new_assembly_neighbourhood_60kb.tsv): the X:19.05 Mb pair lies among unrelated genes (FoxO-like, Mcm5, Nucleobindin);
  CD05949 and CD06903 are single loci among unrelated genes. So: 4 genes at 3 loci (one tandem pair), dispersed over chromosomes X and 3,
  unlike the tandem clusters of group 7843 on chromosomes 1 and 2.
- Identity within 16012 ~63% (full length); vs 7843 ~27% over ~60% of length (all-vs-all blastp).

## Other species
- SwiftOrtho (21 proteomes): group contains only the three C. dipterum genes.
- NCBI nr, all species except C. dipterum (remote blastp): failed at NCBI (CPU limit); replaced by two restricted searches.
- NCBI RefSeq, Insecta except C. dipterum (results/remote_refseq_insecta.tsv; E < 1e-10, 50 hits per query): close relatives only in the
  baetid mayfly Neocloeon triangulifer (9 accessions = 5 distinct close genes at 45-58% identity, best 56-58% over 97-100% of the query; XP_059470729/30/31 are isoforms of one gene; LOC132204447 is distant, ~28%); all other insects
  (Thermobia, Periplaneta, Thrips, Lepidoptera, Hymenoptera...) <= ~30% over comparable lengths (one Thrips hit 38.8% over 45%).
  -> group 16012 is a mayfly-specific lineage of Methuselah-like receptors; 'C. dipterum-only' in SwiftOrtho reflects the absence of other
  mayflies among the 21 proteomes.
- NCBI nr restricted to Ephemeroptera (results/remote_nr_ephemeroptera.tsv): pending at the time of writing.
- Figure: code/plot_methuselah_figure.py -> figures/supplementary/Supplementary_Figure_S7.* (Supplementary Fig. 7 since 6 Dec, by first-citation order)
