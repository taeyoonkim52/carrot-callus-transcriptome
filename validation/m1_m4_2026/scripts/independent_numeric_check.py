"""Separate implementation: direct resampled means, pandas set operations and centered dot products.
Does not import or execute the production validation script or old workflow entry points.
"""
from pathlib import Path
import os
for v in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[v]='1'
import numpy as np,pandas as pd,itertools,json,hashlib,time
R=Path(__file__).resolve().parents[3];O=Path(__file__).resolve().parents[1];P=R/'publication';F=P/'frozen';G=['C815','C819','C824','Ws'];beg=time.perf_counter();checks=[]
def ck(label,x):
 assert bool(x),label
 checks.append(label)
def read(name):return pd.read_csv(O/name,sep='\t',float_precision='round_trip')
def close(a,b):return np.allclose(a,b,atol=5e-13,rtol=5e-14,equal_nan=True)
def corr(a,b):
 x=a-np.average(a);y=b-np.average(b);return np.dot(x,y)/np.sqrt(np.dot(x,x)*np.dot(y,y))
z=np.load(F/'technical_expression_unicode.npz',allow_pickle=False);Y=z['Y'];C=z['cpm'].T;genes=z['genes'].astype(str);ids=z['sample_ids'].astype(str);m=pd.read_csv(F/'primary/sample_manifest_24.tsv',sep='\t').set_index('sample').loc[ids];index={s:i for i,s in enumerate(ids)}
cells={(g,t):np.where((m.genotype.to_numpy()==g)&(m.day.to_numpy()==t))[0] for g in G for t in [0,20]}
f=pd.read_csv(F/'primary/interaction_summary.tsv',sep='\t',dtype={'gene_id':str},float_precision='round_trip').set_index('gene_id');fc=f[[g+'_log2FC' for g in G]];baseline=set(f.index[f.conserved_core]);effects=fc.to_numpy()
# Reconstruct all fitted effects from the saved primary NB coefficient/design columns, no refit.
model=np.load(F/'primary_model.npz',allow_pickle=False);cols=list(model['design_columns']);beta=model['log_coefficients'];t=cols.index('time[T.D20]')
ef=np.column_stack([(beta[:,t]+(beta[:,cols.index(f'genotype[T.{g}]:time[T.D20]')] if g!='C815' else 0))/np.log(2) for g in G]);ck('All 99,844 primary fitted effects recovered from frozen coefficients',close(ef,effects))
raw=f.balanced_time_p.to_numpy();valid=model['valid_inference'];q=np.full(len(raw),np.nan);indices=sorted([i for i in range(len(raw)) if valid[i] and np.isfinite(raw[i])],key=lambda i:raw[i]);last=1.
for rank in range(len(indices),0,-1):
 i=indices[rank-1];last=min(last,raw[i]*len(indices)/rank);q[i]=last
ck('Balanced-time BH FDR reconstructed without changing primary family',close(q,f.balanced_time_FDR))
def select(frame,minimum,maximum):
 # A different expression from the production min/ptp Boolean mask.
 e=frame[[g+'_log2FC' for g in G]];positive=e.gt(0).sum(axis=1).eq(4);negative=e.lt(0).sum(axis=1).eq(4)
 good=(positive|negative)&~e.abs().lt(minimum).any(axis=1)&e.max(axis=1).sub(e.min(axis=1)).le(maximum)&frame.balanced_time_FDR.le(.05)
 return set(frame.index[good])
grid=read('05_M4_THRESHOLD_GRID.tsv');sets={};up=set(f.index[f.balanced_time_log2FC>0]);down=set(f.index[f.balanced_time_log2FC<0])
for row in grid.to_dict('records'):
 s=select(f,row['minimum_absolute_log2FC'],row['maximum_response_range_log2']);sets[row['threshold_id']]=s
 ck('Grid counts '+row['threshold_id'],len(s)==row['core_genes'] and len(s&baseline)==row['overlap_original_968'] and len(s&up)==row['up'] and len(s&down)==row['down'])
 ck('Grid proportions '+row['threshold_id'],close([100*len(s)/24961,len(s&baseline)/968,len(s&baseline)/len(s|baseline)],[row['percent_universe'],row['fraction_original_retained'],row['jaccard_original']]))
ck('Exact original 968 IDs reproduced',sets['min0.5_range1']==baseline)
for row in read('06_M4_CORE_OVERLAP.tsv').to_dict('records'):
 a,b=sets[row['threshold_a']],sets[row['threshold_b']];ck('Pairwise grid overlap '+row['threshold_a']+' '+row['threshold_b'],len(a&b)==row['intersection'] and len(a|b)==row['union'] and close(len(a&b)/len(a|b),row['jaccard']))
membership=read('M4_GENE_MEMBERSHIP.tsv');membership.gene_id=membership.gene_id.astype(str)
for name,s in sets.items():ck('Candidate membership '+name,set(membership.loc[membership[name],'gene_id'])==s)
profiles={g:Y[cells[g,20]].sum(0)/3-Y[cells[g,0]].sum(0)/3 for g in G}
mag=read('02_M1_RESPONSE_MAGNITUDE.tsv').set_index('genotype');rel=read('03_M1_RELIABILITY_ANALYSIS.tsv').set_index('genotype')
for g in G:
 r=profiles[g];noise=sum(sum(np.square(Y[cells[g,t]]-Y[cells[g,t]].mean(0)).sum(axis=0)/2)/(24961*3) for t in [0,20]);vc=np.mean((r-r.mean())**2);nc=0
 for t in [0,20]:
  A=Y[cells[g,t]];A=A-A.mean(1)[:,None];nc+=np.sum((A-A.mean(0))**2)/(24961*2*3)
 ck('RMS/noise '+g,close([np.linalg.norm(r)/np.sqrt(24961),noise,np.mean(r*r)-noise],[mag.loc[g,'RMS_response'],mag.loc[g,'estimated_uncentered_sampling_noise_mse'],mag.loc[g,'noise_corrected_squared_RMS']]))
 ck('Centered reliability '+g,close([vc,nc,1-nc/vc],[rel.loc[g,'full_profile_centered_variance'],rel.loc[g,'estimated_centered_sampling_noise'],rel.loc[g,'illustrative_plugin_reliability']]))
# Direct original RNG sampling order, different from batched multinomial-weight calculation.
arr=np.load(O/'validation_arrays.npz',allow_pickle=False);u=arr['union_gene_ids'].astype(str);pos=np.array([np.where(genes==x)[0][0] for x in u]);sign=np.sign(f.loc[u].balanced_time_log2FC.to_numpy());B=2000;rng=np.random.default_rng(20261005);newrms=[];newcorr=[];hits=np.zeros(len(u),int);bootcounts=[]
for b in range(B):
 rv=[]
 for g in G:
  a=rng.choice(cells[g,0],3,replace=True);c=rng.choice(cells[g,20],3,replace=True);rv.append(Y[c].mean(axis=0)-Y[a].mean(axis=0))
 rv=np.array(rv);newrms.append(np.linalg.norm(rv,axis=1)/np.sqrt(24961));newcorr.append([corr(rv[a],rv[c]) for a,c in itertools.combinations(range(4),2)])
 ok=np.equal(np.sign(rv[:,pos]),sign).all(axis=0);hits+=ok;hitgenes=set(u[ok]);bootcounts.append([len(hitgenes&s) for s in sets.values()])
newrms=np.array(newrms);newcorr=np.array(newcorr);ck('All 8,000 bootstrap RMS values independently reproduced',close(newrms,arr['bootstrap_RMS']));ck('All 12,000 bootstrap correlations independently reproduced',close(newcorr,arr['bootstrap_correlations']));ck('All union-gene bootstrap hit counts independently reproduced',np.array_equal(hits,arr['bootstrap_direction_hits']))
saved_rms=read('M1_BOOTSTRAP_MAGNITUDES.tsv');ck('Bootstrap RMS TSV exact numerical content',close(newrms,saved_rms[G]))
ck('All 18,000 grid direction-count values independently reproduced',np.array_equal(bootcounts,read('M4_BOOTSTRAP_DIRECTION_COUNTS.tsv').drop(columns='draw').to_numpy()))
for j,g in enumerate(G):ck('Magnitude intervals '+g,close(np.quantile(newrms[:,j],[.025,.975]),mag.loc[g,['bootstrap_low_025','bootstrap_high_975']].to_numpy(dtype=float)))
point=read('M1_PAIRWISE_ATTENUATION.tsv')
for j,row in enumerate(point.to_dict('records')):
 a,b=row['genotype_a'],row['genotype_b'];atten=np.sqrt(rel.loc[a,'illustrative_plugin_reliability']*rel.loc[b,'illustrative_plugin_reliability']);r=corr(profiles[a],profiles[b]);ck('Correlation and attenuation '+a+' '+b,close([r,*np.quantile(newcorr[:,j],[.025,.975]),atten,r/atten],[row['pearson_r'],row['bootstrap_low_025'],row['bootstrap_high_975'],row['illustrative_attenuation_factor'],row['illustrative_classical_error_corrected_r']]))
splits=read('M1_SPLIT_CONFIGURATIONS.tsv');assert len(splits)==144
for row in splits.to_dict('records'):
 a0=[index[s] for s in row['A_day0'].split(';')];a1=[index[s] for s in row['A_day20'].split(';')];b0=[index[s] for s in row['B_day0'].split(';')];b1=[index[s] for s in row['B_day20'].split(';')]
 ck('Disjoint split '+str(row['genotype'])+' '+row['scheme']+' '+row['configuration'],not set(a0+a1)&set(b0+b1) and close(corr(Y[a1].mean(0)-Y[a0].mean(0),Y[b1].mean(0)-Y[b0].mean(0)),row['pearson_r']))
for (g,scheme),part in splits.groupby(['genotype','scheme']):
 ck('18 unique configurations '+g+' '+scheme,len(part)==18 and part.configuration.nunique()==18)
 if scheme.startswith('DISJOINT_ALL'):expected=[np.median(part.pearson_r),part.pearson_r.min(),part.pearson_r.max(),part.pearson_r.quantile(.1),part.pearson_r.quantile(.9)];actual=rel.loc[g,['unequal_half_median','unequal_half_min','unequal_half_max','unequal_half_q10','unequal_half_q90']].to_numpy(float)
 else:expected=[np.median(part.pearson_r),part.pearson_r.min(),part.pearson_r.max()];actual=rel.loc[g,['equal_half_median','equal_half_min','equal_half_max']].to_numpy(float)
 ck('Split summary '+g+' '+scheme,close(expected,actual))
for row in read('M1_FULL_SUBSET_CORRELATIONS.tsv').to_dict('records'):
 a,b=row['genotype_a'],row['genotype_b'];rule=row['support_rule'];sel=np.ones(24961,bool)
 if rule.startswith('SAME'):
  cut=float(rule.rsplit('GE',1)[1]);sel=(profiles[a]**2>=cut**2)&(profiles[b]**2>=cut**2)
 elif rule!='ALL_FIXED_UNIVERSE':
  cut=float(rule.split('CPM')[1].split('_')[0]);timepoints=[0] if rule.startswith('BASELINE') else [0,20]
  for g in G:
   for t in timepoints:sel&=np.count_nonzero(C[cells[g,t]]>=cut,axis=0)>=2
 ck('Support subset '+a+' '+b+' '+rule,sel.sum()==row['genes'] and close(corr(profiles[a][sel],profiles[b][sel]),row['pearson_r']))
# Independently verify every held-out estimate and training selection using recorded sample identities.
cross=read('M1_CROSSFIT_DETAIL.tsv')
for row in cross.to_dict('records'):
 a,b=row['genotype_a'],row['genotype_b'];ti=[index[row[x]] for x in ['test_day0_a','test_day20_a','test_day0_b','test_day20_b']];tr=[np.array([i for i in cells[g,t] if i!=test]) for (g,t),test in zip([(a,0),(a,20),(b,0),(b,20)],ti)];sel=np.ones(24961,bool)
 for group in tr:sel&=np.max(C[group],axis=0)>=1
 rule=row['support_rule'];da=Y[tr[1]].mean(0)-Y[tr[0]].mean(0);db=Y[tr[3]].mean(0)-Y[tr[2]].mean(0)
 if rule!='NO_RESPONSE_SELECTION':
  cut=float(rule.split('GE')[1]);aa=da*da>=cut*cut;bb=db*db>=cut*cut;sel&=(aa&bb) if 'BOTH' in rule else (aa|bb)
 ea=(Y[ti[1]]-Y[ti[0]])[sel];eb=(Y[ti[3]]-Y[ti[2]])[sel]
 ck('Crossfit '+a+' '+b+' '+row['split']+' '+rule,int(sel.sum())==row['genes'] and close(corr(ea,eb),row['heldout_pearson_r']) and close(np.mean(np.sign(ea)==np.sign(eb)),row['heldout_same_direction_fraction']))
for row in read('M1_CROSSFIT_SUMMARY.tsv').to_dict('records'):
 p=cross[(cross.genotype_a==row['genotype_a'])&(cross.genotype_b==row['genotype_b'])&(cross.support_rule==row['support_rule'])];v=p.heldout_pearson_r.to_numpy();ck('Crossfit aggregates '+row['genotype_a']+' '+row['genotype_b']+' '+row['support_rule'],len(p)==81 and close([p.genes.median(),p.genes.min(),p.genes.max(),np.median(v),min(v),max(v),np.quantile(v,.1),np.quantile(v,.9),np.mean(v>0)],[row[x] for x in ['median_genes','minimum_genes','maximum_genes','heldout_r_median','heldout_r_min','heldout_r_max','heldout_r_q10','heldout_r_q90','fraction_configurations_r_positive']]))
# Re-select from verified saved 23-library fits, independently accumulate per-gene counts.
counts={name:{g:0 for g in s} for name,s in sets.items()};detail=read('M4_DISH_OMISSION_DETAIL.tsv').set_index(['omitted_sample','threshold_id'])
for sample in ids:
 with np.load(R/'work/interaction_architecture'/('omit_'+sample+'.npz'),allow_pickle=False) as om:
  frame=pd.DataFrame(om['effects'],index=genes,columns=[g+'_log2FC' for g in G]);frame['balanced_time_FDR']=om['time_q']
 for row in grid.to_dict('records'):
  name=row['threshold_id'];chosen=select(frame,row['minimum_absolute_log2FC'],row['maximum_response_range_log2']);keep=chosen&sets[name];record=detail.loc[sample,name];ck('Omission '+sample+' '+name,len(chosen)==record.genes_meeting_full_criteria_after_omission and len(keep)==record.original_candidates_retained and close(len(keep)/len(sets[name]),record.retention_fraction))
  for g in keep:counts[name][g]+=1
gene_rows=read('M4_GENE_STABILITY.tsv');gene_rows.gene_id=gene_rows.gene_id.astype(str);prob=dict(zip(u,hits/2000))
for row in gene_rows.to_dict('records'):
 p=prob[row['gene_id']];r=counts[row['threshold_id']][row['gene_id']]/24;ck('Gene stability '+row['threshold_id']+' '+row['gene_id'],close([p,r],[row['bootstrap_direction_probability'],row['full_criteria_dish_omission_retention_fraction']]) and bool(row['jointly_stable'])==(p>=.9 and r>=.8))
for row in read('07_M4_STABILITY_ANALYSIS.tsv').to_dict('records'):
 name=row['threshold_id'];s=sets[name];bp=np.array([prob[g] for g in s]);rp=np.array([counts[name][g]/24 for g in s]);stable={g for g in s if prob[g]>=.9 and counts[name][g]/24>=.8}
 ck('All stability aggregates '+name,len(s)==row['core_genes'] and len(stable)==row['jointly_stable_genes'] and len(stable&up)==row['jointly_stable_up'] and len(stable&down)==row['jointly_stable_down'] and close([np.median(bp),np.sum(bp>=.9),np.median(rp),np.sum(rp>=.8),len(stable)/len(s)],[row['bootstrap_direction_probability_median'],row['genes_bootstrap_direction_GE09'],row['full_criteria_omission_retention_median'],row['genes_omission_retention_GE08'],row['jointly_stable_fraction']]))
for row in read('INPUT_SHA256.tsv').to_dict('records'):ck('Protected input unchanged '+row['path'],hashlib.sha256(Path(row['path']).read_bytes()).hexdigest()==row['sha256'])
result={'status':'PASS','checks':len(checks),'elapsed_seconds':time.perf_counter()-beg,'direct_bootstrap_draws':2000,'all_crossfit_rows_verified':3402,'all_saved_omission_fits_verified':24,'all_gene_stability_rows_verified':len(gene_rows),'method':'Separate direct-mean bootstrap and pandas/set-based threshold implementation; no production validation imports','check_labels':checks};assert not (O/'INDEPENDENT_NUMERICAL_VALIDATION.json').exists();(O/'INDEPENDENT_NUMERICAL_VALIDATION.json').write_text(json.dumps(result,indent=2),encoding='utf8');print(json.dumps({k:v for k,v in result.items() if k!='check_labels'},indent=2))
