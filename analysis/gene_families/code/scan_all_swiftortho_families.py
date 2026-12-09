#!/usr/bin/env python3
"""Gene-family over-representation scan (Fig. 5A; Supplementary Data 5): every SwiftOrtho APC group with at least one DESeq2-tested gene,
seven comparisons, one-sided hypergeometric test, BH within each comparison. Inputs: analysis/differential_expression/results/
02_INTEGRATED_GENE_MATRIX.tsv, data/orthology (APC groups), data/predictions/swiftortho (fly labels), data/genome (GFF loci).
Usage: python3 scan_all_swiftortho_families.py

Scan all SwiftOrtho groups across seven DESeq2 contrasts and audit trajectories/loci."""
from __future__ import annotations
import csv, gzip, math
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

def bh_adjust(p):
 """Benjamini-Hochberg adjusted p-values in original row order."""
 p=np.asarray(p,dtype=float)
 order=np.argsort(p,kind='stable')
 ranked=p[order]*len(p)/np.arange(1,len(p)+1)
 adjusted=np.minimum.accumulate(ranked[::-1])[::-1]
 out=np.empty_like(adjusted)
 out[order]=np.clip(adjusted,0,1)
 return out

REPO = Path(__file__).resolve().parents[3]
ROOT = REPO/'data'
OUT = Path(__file__).resolve().parents[1]
T = OUT/'results'; T.mkdir(exist_ok=True)
M = pd.read_csv(REPO/'analysis/differential_expression/results/02_INTEGRATED_GENE_MATRIX.tsv',sep='\t',low_memory=False).set_index('gene')
SW = pd.read_csv(ROOT/'predictions/swiftortho/DROME_swiftuniprot2GO.csv',sep='\t',dtype=str)
SW['gene']=SW.cloeon_gene.str.extract(r'(CD\d+)$')[0]
# The fly GO-transfer export annotates only a subset of APC groups. Use the
# complete APC membership for the family tests; use the fly file for labels.
apc=ROOT/'orthology/MASTER_CD_UNIPROT_197152_23_APC_MASTER_GENES_60.apc.OG.tsv'
allmembers={}
with apc.open(newline='') as handle:
 for row in csv.reader(handle,delimiter='\t'):
  if row:
   genes={v.split('|',1)[1].removeprefix('CLODIP_2_') for v in row[1:] if v.startswith('Cloeon|')}
   if genes: allmembers[row[0]]=genes
groups={g:s&set(M.index) for g,s in allmembers.items()}
groups={g:s for g,s in groups.items() if s}
assert len(M)==13894 and len(groups)==8097 and len(groups['16172'])==73 and len(allmembers['16172'])==80

defs=[
 ('stage1_DE','stage0_DE_FDR05_absLFC1','stage_0_regeneration_vs_control_log2FoldChange'),
 ('stage2_DE','stage1_DE_FDR05_absLFC1','stage_1_regeneration_vs_control_log2FoldChange'),
 ('stage3_DE','stage2_DE_FDR05_absLFC1','stage_2_regeneration_vs_control_log2FoldChange'),
 ('early_temporal','time0_1_regeneration_FDR05','time_0_1_regeneration_log2FoldChange'),
 ('late_temporal','time1_2_regeneration_FDR05','time_1_2_regeneration_log2FoldChange'),
 ('early_interaction','time0_1_interactions_FDR05','time_0_1_interactions_log2FoldChange'),
 ('late_interaction','time1_2_interactions_FDR05','time_1_2_interactions_log2FoldChange'),
]
hitsets={label:set(M.index[M[flag].astype(str)=='True']) for label,flag,_ in defs}
N=len(M)
records=[]
for group, genes in groups.items():
 n=len(genes)
 for label,_,lfc in defs:
  hits=hitsets[label]; a=len(genes&hits); b=n-a; c=len(hits)-a; d=N-n-c
  p=float(hypergeom.sf(a-1,N,n,len(hits)))
  odds=(a*d/(b*c)) if b*c else (float('inf') if a*d else float('nan'))
  expected=n*len(hits)/N
  signvals=M.loc[sorted(genes&hits),lfc].dropna().to_numpy(dtype=float) if a else np.array([])
  records.append({'orthogroup_number':group,'contrast':label,'group_models_n':len(allmembers[group]),
   'group_tested_n':n,'group_detection_fraction':n/len(allmembers[group]),'universe_n':N,
   'contrast_significant_n':len(hits),'family_significant_n':a,'expected_n':expected,
   'odds_ratio':odds,'p_one_sided':p,'significant_genes':','.join(sorted(genes&hits)),
   'positive_effect_n':int((signvals>0).sum()),'negative_effect_n':int((signvals<0).sum())})
scan=pd.DataFrame(records)
scan['padj_BH_within_contrast']=np.nan
for label,_,_ in defs:
 ix=scan.contrast==label
 scan.loc[ix,'padj_BH_within_contrast']=bh_adjust(scan.loc[ix,'p_one_sided'])
scan['padj_BH_all_7_scans']=bh_adjust(scan.p_one_sided)
scan=scan.sort_values(['contrast','p_one_sided','orthogroup_number'])
scan.to_csv(T/'03_ALL_SWIFTORTHO_ENRICHMENT_SCAN.tsv',sep='\t',index=False)

# Original annotation: Drosophila gene labels and GO biological-process descriptions.
annotations={}
for group, sub in SW.groupby('orthogroup_number'):
 dro=[v for v in sub.DROME_gene.dropna().unique() if v]
 sy=[v for v in sub.synonym.dropna().unique() if v]
 bp=[v for v in sub.loc[sub.category=='BP','description'].dropna().unique() if v]
 annotations[group]={'DROME_genes':'; '.join(dro[:8]),'DROME_synonyms':'; '.join(sy[:8]),
                     'available_BP_annotations':'; '.join(bp[:5]),'DROME_gene_label_count':len(dro)}

# GFF gene intervals provide an annotated-locus audit, not copy-number validation.
positions={}; scaffold_lengths={}
with gzip.open(ROOT/'genome/GCA_902829235.1_CLODIP2_genomic.gff.gz','rt') as fh:
 for line in fh:
  if line.startswith('#'): continue
  f=line.rstrip().split('\t')
  if len(f)!=9: continue
  a=dict(x.split('=',1) for x in f[8].split(';') if '=' in x)
  if f[2]=='region': scaffold_lengths[f[0]]=int(f[4])
  elif f[2]=='gene':
   gene=a.get('locus_tag','').split('_')[-1]
   if gene.startswith('CD'): positions[gene]=(f[0],int(f[3]),int(f[4]),f[6])

group_loci={}; member_loci=[]
for group, members in allmembers.items():
 found=[g for g in members if g in positions]
 overlaps=[]; edge=[]; close=[]
 for i,g in enumerate(sorted(found)):
  seq,start,end,strand=positions[g]
  at_edge=start==1 or end==scaffold_lengths.get(seq)
  if at_edge: edge.append(g)
  for h in sorted(found)[i+1:]:
   seq2,start2,end2,_=positions[h]
   if seq==seq2:
    gap=max(start2-end-1,start-end2-1,0)
    if start<=end2 and start2<=end: overlaps.append((g,h))
    if gap<=1000: close.append((g,h))
  member_loci.append({'orthogroup_number':group,'gene':g,'scaffold_accession':seq,
   'start_1based':start,'end_1based':end,'strand':strand,'gene_span_bp':end-start+1,
   'scaffold_edge':at_edge,'DESeq2_tested':g in M.index})
 group_loci[group]={'models_with_GFF_locus_n':len(found),'scaffolds_n':len({positions[g][0] for g in found}),
  'overlapping_same_group_gene_pairs_n':len(overlaps),'close_within_1kb_pairs_n':len(close),
  'scaffold_edge_models_n':len(edge),'overlap_gene_pairs':'; '.join(f'{a}/{b}' for a,b in overlaps[:12])}
pd.DataFrame(member_loci).to_csv(T/'03_ALL_SWIFTORTHO_MEMBER_LOCI.tsv',sep='\t',index=False)

sig=scan[scan.padj_BH_within_contrast<.05].copy()
for col in next(iter(annotations.values())): sig[col]=sig.orthogroup_number.map(lambda g:annotations.get(g,{}).get(col,''))
for col in next(iter(group_loci.values())): sig[col]=sig.orthogroup_number.map(lambda g:group_loci[g][col])
sig.to_csv(T/'03_SIGNIFICANT_SWIFTORTHO_FAMILIES.tsv',sep='\t',index=False)

# Across-contrast member change, sign coordination, and normalized six-group profiles.
summary=[]; profiles=[]
scan_by_group={g:v for g,v in scan.groupby('orthogroup_number')}
for group, genes in groups.items():
 n=len(genes); per={label:genes&hitsets[label] for label,_,_ in defs}
 selected=set().union(*per.values())
 stage_union=set().union(*(per[x] for x in ('stage1_DE','stage2_DE','stage3_DE')))
 temporal_union=per['early_temporal']|per['late_temporal']
 cross_stage_unique=any(per[a]-per[b] and per[b]-per[a] for a,b in [('stage1_DE','stage2_DE'),('stage1_DE','stage3_DE'),('stage2_DE','stage3_DE'),('early_temporal','late_temporal')])
 earlyvals=M.loc[sorted(genes),'time_0_1_regeneration_log2FoldChange'].dropna().to_numpy(dtype=float)
 latevals=M.loc[sorted(genes),'time_1_2_regeneration_log2FoldChange'].dropna().to_numpy(dtype=float)
 def agreement(v):
  if not len(v): return np.nan
  return max(int((v>0).sum()),int((v<0).sum()))/len(v)
 means=[]
 for condition in ('regeneration','control'):
  for stage in (0,1,2):
   means.append(np.log2(M.loc[sorted(genes),f'normalized_stage{stage}_{condition}'].astype(float).to_numpy()+1))
 ar=np.column_stack(means); center=ar-ar.mean(axis=1,keepdims=True)
 med=np.median(center,axis=0)
 profiles.append({'orthogroup_number':group,'group_tested_n':n,**{f'{c}_stage{s}_centered_log2_median':float(med[j]) for j,(c,s) in enumerate((c,s) for c in ('regeneration','control') for s in (1,2,3))},
                  'mean_member_profile_dispersion':float(np.mean(np.std(center-med,axis=0)))})
 gscan=scan_by_group[group]
 qmin=gscan.padj_BH_within_contrast.min()
 qglobal=gscan.padj_BH_all_7_scans.min()
 item={'orthogroup_number':group,'group_models_n':len(allmembers[group]),'group_tested_n':n,
  'detection_fraction':n/len(allmembers[group]),'any_requested_significant_members_n':len(selected),
  'any_requested_significant_fraction_tested':len(selected)/n,
  'stage_DE_union_n':len(stage_union),'temporal_DE_union_n':len(temporal_union),
  'contrasts_with_family_overrep_FDR05_n':sum(gscan.padj_BH_within_contrast<.05),
  'min_FDR_within_contrast':qmin,'min_FDR_all_7_scans':qglobal,
  'distinct_member_subsets_across_stage_or_temporal':cross_stage_unique,
  'early_regeneration_effect_sign_agreement_all_tested':agreement(earlyvals),
  'late_regeneration_effect_sign_agreement_all_tested':agreement(latevals),
  **{f'{label}_significant_n':len(per[label]) for label,_,_ in defs},
  **annotations.get(group,{'DROME_genes':'','DROME_synonyms':'','available_BP_annotations':'','DROME_gene_label_count':0}),**group_loci[group]}
 early_hit_vals=M.loc[sorted(per['early_temporal']),'time_0_1_regeneration_log2FoldChange'].to_numpy(dtype=float) if per['early_temporal'] else np.array([])
 late_hit_vals=M.loc[sorted(per['late_temporal']),'time_1_2_regeneration_log2FoldChange'].to_numpy(dtype=float) if per['late_temporal'] else np.array([])
 if len(early_hit_vals)>=3 and len(late_hit_vals)>=3 and agreement(early_hit_vals)>=.8 and agreement(late_hit_vals)>=.8 and np.median(early_hit_vals)*np.median(late_hit_vals)<0:
  pattern='coordinated_temporal_reversal_among_significant_members'
 elif len(early_hit_vals)>=3 and agreement(early_hit_vals)>=.8 and len(late_hit_vals)>=3 and agreement(late_hit_vals)<.8:
  pattern='coordinated_early_heterogeneous_late'
 elif n>=3 and len(selected)>=2 and cross_stage_unique:
  pattern='sequential_or_mixed_member_subsets'
 elif n>=3 and len(selected)>=2:
  pattern='other_mixed_member_response'
 else:
  pattern='insufficient_member_evidence'
 item['trajectory_pattern_descriptive']=pattern
 item['early_temporal_sign_agreement_among_significant']=agreement(early_hit_vals)
 item['late_temporal_sign_agreement_among_significant']=agreement(late_hit_vals)
 summary.append(item)
summary=pd.DataFrame(summary)
summary['ranking_score_descriptive']=(summary.contrasts_with_family_overrep_FDR05_n*20+
 summary.distinct_member_subsets_across_stage_or_temporal.astype(int)*5+
 np.minimum(summary.any_requested_significant_members_n,10)+
 np.minimum(summary.stage_DE_union_n,5)+np.minimum(summary.temporal_DE_union_n,5))
summary=summary.sort_values(['ranking_score_descriptive','min_FDR_within_contrast'],ascending=[False,True])
summary.to_csv(T/'03_SWIFTORTHO_FAMILY_COMPARATIVE_RANKING.tsv',sep='\t',index=False)
pd.DataFrame(profiles).to_csv(T/'03_SWIFTORTHO_FAMILY_SIX_GROUP_PROFILES.tsv',sep='\t',index=False)
print('groups',len(groups),'significant rows',len(sig),'significant groups',sig.orthogroup_number.nunique())
print(sig.groupby('contrast').size().to_string())
print('group16172',summary.loc[summary.orthogroup_number=='16172',['group_models_n','group_tested_n','any_requested_significant_members_n','contrasts_with_family_overrep_FDR05_n','ranking_score_descriptive']].to_dict('records'))
print('sequential groups >=3 tested and >=2 hits',sum((summary.group_tested_n>=3)&(summary.any_requested_significant_members_n>=2)&summary.distinct_member_subsets_across_stage_or_temporal))
