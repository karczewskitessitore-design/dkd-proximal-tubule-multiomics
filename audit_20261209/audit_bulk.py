from pathlib import Path
import pandas as pd,numpy as np,re,json
from scipy import stats
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests
O=(Path.cwd() / 'audit_20261209'); T=O/'tables'; P=Path.cwd()
def save(x,n): x.to_csv(T/n,index=False,encoding='utf-8-sig')
tr=pd.read_csv(T/'GSE96804_audit_expression.csv'); hubs=pd.read_csv(P/'results/bulk_ml/final_ml_hub_genes.csv').hub_gene.tolist()
rng=np.random.default_rng(20261209);rows=[];ids={}
for co in ['GSE30528','GSE30529']:
 v=pd.read_csv(T/f'{co}_audit_expression.csv'); meta=pd.read_csv(T/f'{co}_sample_metadata.csv');ids[co]=set(meta.title.str.extract(r'Kidney ([0-9]+)',expand=False).dropna())
 for g in hubs:
  d=tr.loc[tr.group=='DKD',g].median()-tr.loc[tr.group=='Control',g].median(); sign=1 if d>0 else -1
  y=(v.group=='DKD').astype(int).to_numpy();s=v[g].to_numpy()*sign;a=roc_auc_score(y,s)
  pos=s[y==1];neg=s[y==0];boot=[]
  for _ in range(2000):
   p=rng.choice(pos,len(pos),replace=True);n=rng.choice(neg,len(neg),replace=True)
   boot.append(((p[:,None]>n).sum()+.5*(p[:,None]==n).sum())/(len(p)*len(n)))
  lo,hi=np.quantile(boot,[.025,.975]);rows.append(dict(cohort=co,gene=g,train_DKD_minus_Control=d,DKD_high_expression=sign==1,auc=a,ci_low=lo,ci_high=hi,CI_method='stratified percentile bootstrap, 2000, seed20261209'))
save(pd.DataFrame(rows),'ROC_training_locked_direction.csv')
save(pd.DataFrame({'shared_individual_id':sorted(ids['GSE30528']&ids['GSE30529'])}),'Woroniecka_shared_donors.csv')
nq=pd.read_csv(P/'data/bulk/nephroseq_clinical.csv'); meta=pd.read_csv(T/'GSE104954_sample_metadata.csv'); exp=pd.read_csv(T/'GSE104954_audit_expression.csv').set_index('sample_id')
target=hubs+['ACSL4','ALOX5','PPARG','CDKN1A','HAVCR1','VCAM1','RORA','PTGER3','CYSLTR1','PPARA','VDR','COL1A1','ACTA2','TGFB1']
save(pd.DataFrame({'gene':target,'available_in_GSE104954_cached_matrix':[g in exp.columns for g in target]}),'clinical_target_gene_availability.csv')
def geo_key(s):return re.sub(r'_ld(\d+)$',r'_stanford\1',re.sub(r'^(H\d+)-Tub-',r'\1_',s).lower().replace('&','.'))
def ju_key(s):
 p=s.split('.'); pre=re.sub('Tub$','',p[0]).lower();tail='.'.join(p[2:]).lower();f=re.search(r'fsgs\.mcd\d+',tail)
 return pre+'_'+(f[0] if f else p[-1].lower())
ju=nq[nq.dataset=='Ju CKD TubInt'].copy();ju['key']=ju.sample_name.map(ju_key);meta['key']=meta.title.map(geo_key)
save(ju[ju.key.duplicated(False)],'Ju_duplicate_matching_keys.csv')
# Preserve original first-match semantics but expose duplicate keys rather than silently endorse.
cl=meta.merge(ju[['key','sample_name','egfr']].drop_duplicates('key'),on='key',how='left',validate='many_to_one',indicator=True)
sch=nq[nq.dataset=='Schmid Diabetes TubInt'].copy();sch['key']='h1_'+sch.sample_name.str.lower()
cl=cl.merge(sch[['key','proteinuria']].drop_duplicates('key'),on='key',how='left',validate='many_to_one');save(cl,'clinical_sample_mapping_audit.csv')
# Also expose unmatched DN records and source naming so missing subgroups are not mistaken for negative results.
save(ju,'Ju_source_keys.csv');save(cl.groupby(['diagnosis','_merge'],observed=True).size().reset_index(name='n'),'clinical_matching_by_diagnosis.csv')
rows=[]
for label,sub,trait in [('Ju_All',cl,'egfr'),('Ju_DKD_only',cl[cl.diagnosis.str.contains('Diabetic',case=False,na=False)],'egfr'),('Schmid_All_available',cl,'proteinuria'),('Schmid_DKD_only',cl[cl.diagnosis.str.contains('Diabetic',case=False,na=False)],'proteinuria')]:
 for g in [c for c in exp.columns if c!='group']:
  q=sub[['geo_accession',trait]].dropna();q=q[q.geo_accession.isin(exp.index)];x=exp.loc[q.geo_accession,g].to_numpy();y=q[trait].to_numpy();ok=np.isfinite(x)&np.isfinite(y)
  if ok.sum()>=6:r,p=stats.spearmanr(x[ok],y[ok]);rows.append(dict(cohort=label,gene=g,trait=trait,n=int(ok.sum()),rho=r,p=p))
out=pd.DataFrame(rows);out['fdr']=out.groupby(['cohort','trait']).p.transform(lambda v:multipletests(v,method='fdr_bh')[1]);save(out,'clinical_recheck_22genes.csv')
print('shared donors',len(ids['GSE30528']&ids['GSE30529']));print(cl.groupby(['diagnosis','_merge'],observed=True).size().to_string());print('proteinuria diagnoses',cl[cl.proteinuria.notna()].diagnosis.value_counts().to_dict());print(pd.DataFrame(rows).query("gene in ['LPCAT3','FN1','VDR']").to_string(index=False))
