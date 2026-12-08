"""Targeted validation only. Reads historical inputs; writes exclusively to this new output tree."""
from pathlib import Path
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import json,hashlib,itertools,time,math
import numpy as np,pandas as pd
R=Path(__file__).resolve().parents[3];O=Path(__file__).resolve().parents[1];P=R/'publication';F=P/'frozen';G=['C815','C819','C824','Ws'];pairs=list(itertools.combinations(range(4),2));start=time.perf_counter()
assert (O/'INPUTS_VERIFIED.json').exists();assert not (O/'COMPUTATION_COMPLETE.json').exists()
for row in pd.read_csv(O/'INPUT_SHA256.tsv',sep='\t').to_dict('records'):assert hashlib.sha256(Path(row['path']).read_bytes()).hexdigest()==row['sha256']
def emit(name,rows):
 path=O/name;assert not path.exists(),f'Refuse overwrite {path}';pd.DataFrame(rows).to_csv(path,sep='\t',index=False,float_format='%.15g')
def status(stage,**kw):
 # Append-only execution journal; never touches old workflow status.
 with (O/'execution.jsonl').open('a',encoding='utf8') as f:f.write(json.dumps({'stage':stage,'elapsed_seconds':time.perf_counter()-start,**kw})+'\n')
z=np.load(F/'technical_expression_unicode.npz',allow_pickle=False);Y=z['Y'];CPM=z['cpm'].T;genes=z['genes'].astype(str);ids=z['sample_ids'].astype(str);n=len(genes)
meta=pd.read_csv(F/'primary/sample_manifest_24.tsv',sep='\t',dtype={'day':str}).set_index('sample').loc[ids]
cells=[[np.flatnonzero(((meta.genotype==g)&(meta.day==t)).to_numpy()) for t in ['0','20']] for g in G]
response=np.array([Y[c[1]].mean(0)-Y[c[0]].mean(0) for c in cells]);centered=response-response.mean(axis=1,keepdims=True)
f=pd.read_csv(F/'primary/interaction_summary.tsv',sep='\t',dtype={'gene_id':str},float_precision='round_trip');effects=f[[g+'_log2FC' for g in G]].to_numpy();q=f.balanced_time_FDR.to_numpy();original=f.conserved_core.to_numpy();sgn=np.sign(f.balanced_time_log2FC.to_numpy())
def mask_for(e,q,a,b):return ((e>0).all(1)|(e<0).all(1))&(np.abs(e).min(1)>=a)&(np.ptp(e,axis=1)<=b)&(q<=.05)
thresholds=list(itertools.product([.3,.5,1.],[.75,1.,1.5]));masks=np.array([mask_for(effects,q,a,b) for a,b in thresholds]);assert np.array_equal(masks[thresholds.index((.5,1.))],original)
union=masks.any(0);u=np.flatnonzero(union);boot_hits=np.zeros(len(u),dtype=int);gridrows=[];names=[f'min{a:g}_range{b:g}' for a,b in thresholds]
for k,(a,b) in enumerate(thresholds):
 mask=masks[k];inter=int((mask&original).sum());either=int((mask|original).sum())
 gridrows.append(dict(threshold_id=names[k],minimum_absolute_log2FC=a,maximum_response_range_log2=b,balanced_time_FDR_cutoff=.05,universe=n,core_genes=int(mask.sum()),up=int((mask&(sgn>0)).sum()),down=int((mask&(sgn<0)).sum()),percent_universe=100*mask.mean(),overlap_original_968=inter,fraction_original_retained=inter/968,jaccard_original=inter/either,original_cell=(a==.5 and b==1)))
emit('05_M4_THRESHOLD_GRID.tsv',gridrows)
overlap=[]
for i,j in itertools.product(range(9),repeat=2):
 a,b=masks[i],masks[j];intersection=int((a&b).sum());total=int((a|b).sum());overlap.append(dict(threshold_a=names[i],threshold_b=names[j],genes_a=int(a.sum()),genes_b=int(b.sum()),intersection=intersection,union=total,jaccard=intersection/total if total else np.nan))
emit('06_M4_CORE_OVERLAP.tsv',overlap)
membership=pd.DataFrame({'gene_id':genes[u],'original_core_968':original[u],'direction':np.where(sgn[u]>0,'up','down')})
for name,mask in zip(names,masks):membership[name]=mask[u]
emit('M4_GENE_MEMBERSHIP.tsv',membership)
status('PRIMARY_AND_GRID_REPRODUCED',union_candidates=len(u))
# Disjoint partitions, no fabricated pairing between Day0 and Day20 suffixes.
splitrows=[];reliability=[];noise_un=[];noise_c=[]
for gi,g in enumerate(G):
 c0,c1=cells[gi];records=[]
 # All-dish partitions: Day0 A singleton, Day20 A singleton or complement of singleton.
 for i,j,orient in itertools.product(range(3),range(3),[0,1]):
  a0=[c0[i]];b0=[x for x in c0 if x!=c0[i]];single=[c1[j]];other=[x for x in c1 if x!=c1[j]];a1,b1=(single,other) if orient==0 else (other,single)
  A=Y[a1].mean(0)-Y[a0].mean(0);B=Y[b1].mean(0)-Y[b0].mean(0)
  assert not (set(a0+a1)&set(b0+b1));value=float(np.corrcoef(A,B)[0,1]);records.append(value)
  splitrows.append(dict(genotype=g,scheme='DISJOINT_ALL_THREE_PER_CELL_UNEQUAL_HALVES',configuration=f'{i+1}_{j+1}_{orient}',A_day0=';'.join(ids[a0]),A_day20=';'.join(ids[a1]),B_day0=';'.join(ids[b0]),B_day20=';'.join(ids[b1]),pearson_r=value))
 equal=[]
 for a0,b0,a1,b1 in itertools.product(range(3),repeat=4):
  if a0==b0 or a1==b1 or (a0,a1)>=(b0,b1):continue
  A=Y[c1[a1]]-Y[c0[a0]];B=Y[c1[b1]]-Y[c0[b0]];value=float(np.corrcoef(A,B)[0,1]);equal.append(value)
  splitrows.append(dict(genotype=g,scheme='DISJOINT_ONE_VERSUS_ONE_WITH_THIRD_UNUSED',configuration=f'{a0+1}_{a1+1}_{b0+1}_{b1+1}',A_day0=ids[c0[a0]],A_day20=ids[c1[a1]],B_day0=ids[c0[b0]],B_day20=ids[c1[b1]],pearson_r=value))
 assert len(records)==len(equal)==18
 no_un=sum(np.var(Y[c],axis=0,ddof=1).mean()/3 for c in [c0,c1]);no_c=sum(np.var(Y[c]-Y[c].mean(axis=1,keepdims=True),axis=0,ddof=1).mean()/3 for c in [c0,c1]);noise_un.append(no_un);noise_c.append(no_c);observed=float(np.mean(centered[gi]**2));plugin=1-no_c/observed
 row=dict(genotype=g,biological_dishes_per_cell=3,independent_partitions_per_scheme=18,partition_results_are_independent_replicates=False,unequal_half_median=np.median(records),unequal_half_min=min(records),unequal_half_max=max(records),unequal_half_q10=np.quantile(records,.1),unequal_half_q90=np.quantile(records,.9),equal_half_median=np.median(equal),equal_half_min=min(equal),equal_half_max=max(equal),full_profile_centered_variance=observed,estimated_centered_sampling_noise=no_c,illustrative_plugin_reliability=plugin,definitive_noise_ceiling=False)
 reliability.append(row)
emit('M1_SPLIT_CONFIGURATIONS.tsv',splitrows);emit('03_M1_RELIABILITY_ANALYSIS.tsv',reliability)
# Whole-dish bootstrap in original source RNG order. Recompute direction probabilities for ALL union genes.
B=2000;rng=np.random.default_rng(20261005);weights=np.zeros((B,4,2,3),dtype=float)
for b in range(B):
 for g in range(4):
  for t in range(2):weights[b,g,t]=np.bincount(rng.choice(3,3,replace=True),minlength=3)/3
rms_boot=np.zeros((B,4));corr_boot=np.zeros((B,6));boot_core_counts=np.zeros((B,9),dtype=int);boot_started=time.perf_counter()
for first in range(0,B,32):
 last=min(first+32,B);rb=np.array([weights[first:last,g,1]@Y[cells[g][1]]-weights[first:last,g,0]@Y[cells[g][0]] for g in range(4)])
 rms_boot[first:last]=np.sqrt(np.mean(rb*rb,axis=2)).T
 cb=rb-rb.mean(2,keepdims=True);ss=np.sum(cb*cb,axis=2)
 for k,(a,b) in enumerate(pairs):corr_boot[first:last,k]=np.sum(cb[a]*cb[b],axis=1)/np.sqrt(ss[a]*ss[b])
 hit=(np.sign(rb[:,:,u])==sgn[u][None,None,:]).all(0);boot_hits+=hit.sum(0)
 for k in range(9):boot_core_counts[first:last,k]=hit[:,masks[k,u]].sum(1)
 if first==0:status('BOOTSTRAP_PILOT',draws=32,seconds=time.perf_counter()-boot_started,projected_seconds=(time.perf_counter()-boot_started)*B/32)
 if first%320==0:status('BOOTSTRAP',complete=last,total=B)
bootprob=boot_hits/B;original_u=original[u];saved=pd.read_csv(F/'architecture/conserved_core_robustness.tsv',sep='\t',dtype={'gene_id':str},float_precision='round_trip').set_index('gene_id').loc[genes[u][original_u]]
assert np.array_equal(bootprob[original_u],saved.bootstrap_all_four_original_direction_probability.to_numpy()),'Original direction probabilities failed independent reproduction'
mag=[];expected=[1.0078596,.8511016,1.007912,.799468]
for g in range(4):
 rms=np.sqrt(np.mean(response[g]**2));assert abs(rms-expected[g])<=5.1e-7
 mag.append(dict(genotype=G[g],universe=n,RMS_response=rms,previous_reported_RMS=expected[g],difference_from_reported=rms-expected[g],bootstrap_replicates=B,bootstrap_seed=20261005,bootstrap_low_025=np.quantile(rms_boot[:,g],.025),bootstrap_high_975=np.quantile(rms_boot[:,g],.975),estimated_uncentered_sampling_noise_mse=noise_un[g],noise_corrected_squared_RMS=rms*rms-noise_un[g],noise_corrected_RMS=np.sqrt(max(0,rms*rms-noise_un[g])),transformation='log2(CPM+1); lengthScaledTPM CPM normalized before universe restriction',response='mean_Day20_minus_mean_Day0; no replicate-suffix pairing'))
emit('02_M1_RESPONSE_MAGNITUDE.tsv',mag)
emit('M1_BOOTSTRAP_MAGNITUDES.tsv',[dict(draw=b+1,**{G[g]:rms_boot[b,g] for g in range(4)}) for b in range(B)])
pairpoint=[]
for k,(a,b) in enumerate(pairs):
 r=float(np.corrcoef(response[a],response[b])[0,1]);la=reliability[a]['illustrative_plugin_reliability'];lb=reliability[b]['illustrative_plugin_reliability'];den=np.sqrt(la*lb) if la>0 and lb>0 else np.nan
 pairpoint.append(dict(genotype_a=G[a],genotype_b=G[b],pearson_r=r,bootstrap_low_025=np.quantile(corr_boot[:,k],.025),bootstrap_high_975=np.quantile(corr_boot[:,k],.975),illustrative_attenuation_factor=den,illustrative_classical_error_corrected_r=r/den if den>0 else np.nan,correction_is_definitive=False))
emit('M1_PAIRWISE_ATTENUATION.tsv',pairpoint)
# Full-data expression support and same-contrast response selection: descriptive sensitivity, NEVER bias-free validation.
support={'ALL_FIXED_UNIVERSE':np.ones(n,bool)}
for cutoff in [1,5]:
 support[f'BASELINE_CPM{cutoff}_GE2_OF3_EVERY_GENOTYPE']=np.array([(CPM[cells[g][0]]>=cutoff).sum(0)>=2 for g in range(4)]).all(0)
 support[f'BOTH_ENDPOINTS_CPM{cutoff}_GE2_OF3_EVERY_CELL']=np.array([(CPM[c]>=cutoff).sum(0)>=2 for cell in cells for c in cell]).all(0)
subrows=[]
for a,b in pairs:
 masks_pair=dict(support)
 for cutoff in [.3,.5,1.]:masks_pair[f'SAME_CONTRAST_PAIR_BOTH_ABS_RESPONSE_GE{cutoff}']=(np.abs(response[a])>=cutoff)&(np.abs(response[b])>=cutoff)
 for name,mask in masks_pair.items():
  size=int(mask.sum());r=float(np.corrcoef(response[a,mask],response[b,mask])[0,1]) if size>=3 else np.nan
  subrows.append(dict(genotype_a=G[a],genotype_b=G[b],support_rule=name,genes=size,pearson_r=r,selection_bias='SAME_NOISY_CONTRAST_EXPLICITLY_SELECTED' if name.startswith('SAME') else 'EXPRESSION_FILTER_NOT_DIRECTION_SELECTION_BUT_USES_SHARED_DATA',independent_validation=False))
emit('M1_FULL_SUBSET_CORRELATIONS.tsv',subrows)
# 81 held-out configurations per pair; train selects, disjoint one-dish contrasts evaluate.
cross=[];rules=[('NO_RESPONSE_SELECTION',0,'none')]+[(f'TRAIN_{mode}_ABS_GE{cut:g}',cut,mode) for cut in [.3,.5,1.] for mode in ['BOTH','EITHER']]
for a,b in pairs:
 for indexes in itertools.product(range(3),repeat=4):
  a0,a1,b0,b1=indexes;test0=[cells[a][0][a0],cells[a][1][a1],cells[b][0][b0],cells[b][1][b1]];train=[[x for x in cells[g][t] if x!=test0[j]] for j,(g,t) in enumerate([(a,0),(a,1),(b,0),(b,1)])]
  assert not (set(test0)&set(sum(train,[])))
  ta=Y[train[1]].mean(0)-Y[train[0]].mean(0);tb=Y[train[3]].mean(0)-Y[train[2]].mean(0);ea=Y[test0[1]]-Y[test0[0]];eb=Y[test0[3]]-Y[test0[2]]
  adequate=np.array([(CPM[idx]>=1).sum(0)>=1 for idx in train]).all(0)
  for name,cut,mode in rules:
   hit=adequate.copy()
   if mode=='BOTH':hit&=(np.abs(ta)>=cut)&(np.abs(tb)>=cut)
   elif mode=='EITHER':hit&=(np.abs(ta)>=cut)|(np.abs(tb)>=cut)
   size=int(hit.sum());r=float(np.corrcoef(ea[hit],eb[hit])[0,1]) if size>=3 else np.nan
   cross.append(dict(genotype_a=G[a],genotype_b=G[b],split='-'.join(str(i+1) for i in indexes),test_day0_a=ids[test0[0]],test_day20_a=ids[test0[1]],test_day0_b=ids[test0[2]],test_day20_b=ids[test0[3]],support_rule=name,genes=size,heldout_pearson_r=r,heldout_same_direction_fraction=np.mean(np.sign(ea[hit])==np.sign(eb[hit])) if size else np.nan))
emit('M1_CROSSFIT_DETAIL.tsv',cross);crossframe=pd.DataFrame(cross);crosssumm=[]
for (a,b,rule),part in crossframe.groupby(['genotype_a','genotype_b','support_rule'],sort=False):
 v=part.heldout_pearson_r.to_numpy();crosssumm.append(dict(genotype_a=a,genotype_b=b,support_rule=rule,configurations=len(v),median_genes=part.genes.median(),minimum_genes=part.genes.min(),maximum_genes=part.genes.max(),heldout_r_median=np.nanmedian(v),heldout_r_min=np.nanmin(v),heldout_r_max=np.nanmax(v),heldout_r_q10=np.nanquantile(v,.1),heldout_r_q90=np.nanquantile(v,.9),fraction_configurations_r_positive=np.mean(v>0),configurations_are_independent=False,quantiles_are_inferential_CI=False))
emit('M1_CROSSFIT_SUMMARY.tsv',crosssumm);status('M1_COMPLETE')
# Full original criteria re-evaluated for EVERY threshold in all 24 verified saved omission fits.
retention=np.zeros((24,9,len(u)),dtype=bool);omissionrows=[]
for i,sample in enumerate(ids):
 with np.load(R/'work/interaction_architecture'/('omit_'+sample+'.npz'),allow_pickle=False) as om:
  oe=om['effects'];oq=om['time_q']
  for k,(a,b) in enumerate(thresholds):
   selected=mask_for(oe,oq,a,b);retention[i,k]=selected[u]&masks[k,u]
   omissionrows.append(dict(omitted_sample=sample,threshold_id=names[k],original_candidate_count=int(masks[k].sum()),genes_meeting_full_criteria_after_omission=int(selected.sum()),original_candidates_retained=int((selected&masks[k]).sum()),retention_fraction=(selected&masks[k]).sum()/masks[k].sum() if masks[k].sum() else np.nan,balanced_time_FDR_recomputed_in_saved_omission_fit=True))
emit('M4_DISH_OMISSION_DETAIL.tsv',omissionrows)
stability=[];gene_stability=[]
for k,(a,b) in enumerate(thresholds):
 selected=masks[k,u];bp=bootprob[selected];rp=retention[:,k,selected].mean(0);stable=(bp>=.9)&(rp>=.8)
 stability.append(dict(threshold_id=names[k],minimum_absolute_log2FC=a,maximum_response_range_log2=b,core_genes=int(selected.sum()),bootstrap_replicates=B,bootstrap_direction_probability_median=np.median(bp),genes_bootstrap_direction_GE09=int((bp>=.9).sum()),omission_fits=24,full_criteria_omission_retention_median=np.median(rp),genes_omission_retention_GE08=int((rp>=.8).sum()),jointly_stable_genes=int(stable.sum()),jointly_stable_fraction=np.mean(stable),jointly_stable_up=int((stable&(sgn[u][selected]>0)).sum()),jointly_stable_down=int((stable&(sgn[u][selected]<0)).sum()),bootstrap_target='All-four original-direction recurrence in log2(CPM+1) response; not FDR/threshold reselection',omission_target='All selection criteria including omission-fit balanced-time FDR',old_core_stability_flags_reused=False))
 for j,p,r,hit in zip(u[selected],bp,rp,stable):gene_stability.append(dict(gene_id=genes[j],threshold_id=names[k],bootstrap_direction_probability=p,full_criteria_dish_omission_retention_fraction=r,jointly_stable=hit,original_core_968=original[j]))
 if a==.5 and b==1:
  assert stable.sum()==800
  assert np.array_equal(rp,saved.dish_omission_original_criteria_retention_fraction.to_numpy())
emit('07_M4_STABILITY_ANALYSIS.tsv',stability);emit('M4_GENE_STABILITY.tsv',gene_stability)
emit('M4_BOOTSTRAP_DIRECTION_COUNTS.tsv',[dict(draw=b+1,**{names[k]:int(boot_core_counts[b,k]) for k in range(9)}) for b in range(B)])
np.savez_compressed(O/'validation_arrays.npz',bootstrap_RMS=rms_boot,bootstrap_correlations=corr_boot,union_gene_ids=genes[u],bootstrap_direction_hits=boot_hits,omission_retention=retention,threshold_masks=masks,genes=genes)
done={'seconds':time.perf_counter()-start,'bootstrap_seconds':time.perf_counter()-boot_started,'bootstrap_draws':2000,'bootstrap_seed':20261005,'union_genes':len(u),'split_configurations':len(splitrows),'crossfit_rows':len(cross),'grid_rows':9,'omission_detail_rows':len(omissionrows),'baseline_stable_reproduced':800,'new_model_fits':0};(O/'COMPUTATION_COMPLETE.json').write_text(json.dumps(done,indent=2));status('COMPUTATION_COMPLETE',**done);print(json.dumps(done,indent=2));print(pd.DataFrame(mag).to_string(index=False));print(pd.DataFrame(reliability).to_string(index=False));print(pd.DataFrame(stability).to_string(index=False))
