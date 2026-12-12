from pathlib import Path
import pandas as pd, numpy as np, json, re
from scipy import stats
from statsmodels.stats.multitest import multipletests
P=Path.cwd(); O=(Path.cwd() / 'audit_20261209'); (O/'tables').mkdir(parents=True, exist_ok=True)
def save(df,name): df.to_csv(O/'tables'/name,index=False,encoding='utf-8-sig')
def bh(df,col='p',out='fdr'):
    df[out]=np.nan; ok=df[col].notna(); df.loc[ok,out]=multipletests(df.loc[ok,col],method='fdr_bh')[1]; return df
m=pd.read_csv(P/'data/for_mebocost/metadata.csv',index_col=0)
save(m.groupby(['sample_id','condition','cell_type']).size().reset_index(name='n_nuclei'),'discovery_cell_counts.csv')
sc=[c for c in m if c.startswith('Metab_') or c.endswith('_Score')]
pt=m[m.cell_type.isin(['PT_Injured','PT_Healthy'])]
av=pt.groupby(['sample_id','condition','cell_type'])[sc].mean().reset_index(); save(av,'discovery_donor_mean_scores.csv')
rows=[]
for s in sc:
    x=av.pivot(index=['sample_id','condition'],columns='cell_type',values=s).dropna()
    d=x.PT_Injured-x.PT_Healthy
    rows.append(dict(score=s,n_donors=len(d),mean_paired_difference=d.mean(),median_paired_difference=d.median(),positive_donors=int((d>0).sum()),p=stats.wilcoxon(d,method='exact').pvalue if (d!=0).any() else 1,method='two-sided exact donor-paired Wilcoxon; exploratory'))
save(bh(pd.DataFrame(rows)),'discovery_donor_paired_tests.csv')
manifest=pd.read_csv(P/'data/spatial/KPMP_Visium/KPMP_Visium_DKD_samples.csv')
manifest['audit_participant_id']=manifest.participant_id.astype(str).str.replace(r'-[CM]$','',regex=True)
manifest['diagnosis']='UNVERIFIED'; manifest['diagnosis_source']=''; manifest['source_match']='none'
soft=O/'sources/GSE183456.soft.txt'
if soft.exists():
    samples=[]
    for b in re.split(r'\^SAMPLE = ',soft.read_text(encoding='utf-8'))[1:]:
        acc=b.splitlines()[0].strip(); title=re.search(r'!Sample_title = (.*)',b)
        disease=re.search(r'!Sample_characteristics_ch1 = disease: (.*)',b)
        if title and disease: samples.append((acc,title[1].strip(),disease[1].strip()))
    for i,r in manifest.iterrows():
        matches=[v for v in samples if v[1].split('/')[0]==r.audit_participant_id]
        if matches:
            ds=set(v[2] for v in matches)
            if len(ds)==1:
                manifest.loc[i,'diagnosis']=next(iter(ds)); manifest.loc[i,'diagnosis_source']=';'.join('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+v[0] for v in matches)
                manifest.loc[i,'source_match']='participant identifier; exact local archive equivalence unverified'
official=O/'tables/kpmp_official_diagnoses.csv'
if official.exists():
    of=pd.read_csv(official).set_index('requested_id')
    manifest['diagnosis']=manifest.audit_participant_id.map(of.adjudicatedCategory)
    manifest['enrollment_category']=manifest.audit_participant_id.map(of.enrollmentCategory)
    manifest['diagnosis_source']='https://atlas.kpmp.org/graphql ; archived sources/kpmp_diagnoses_*.json'
    manifest['source_match']='exact participant ID; archive-to-participant mapping retained from local manifest'
save(manifest,'spatial_sample_provenance_audit.csv')
# Sensitivity analysis: collapse within participant before testing; no inferred diagnosis.
cor=pd.read_csv(P/'results/spatial/all_samples_spot_correlations.csv'); cor=cor.merge(manifest[['sample_id','audit_participant_id']],left_on='sample',right_on='sample_id',validate='many_to_one')
cor=cor[cor.var1!=cor.var2]
part=cor.groupby(['audit_participant_id','var1','var2']).rho.mean().reset_index(); save(part,'spatial_participant_mean_correlations.csv')
rows=[]
for (a,b),g in part.groupby(['var1','var2']):
    v=g.rho.dropna(); rows.append(dict(var1=a,var2=b,n_participants=len(v),median_rho=v.median(),positive_fraction=(v>0).mean(),p=stats.wilcoxon(v,method='auto').pvalue if (v!=0).any() else 1))
save(bh(pd.DataFrame(rows)),'spatial_participant_sensitivity.csv')
n=pd.read_csv(P/'results/spatial/all_samples_niche_enrichment.csv').merge(manifest[['sample_id','audit_participant_id']],left_on='sample',right_on='sample_id',validate='many_to_one')
rows=[]
for s,g in n.groupby('score'):
    q=g.groupby('audit_participant_id')[['mean_niche_ring','mean_target_high','mean_background']].mean()
    for region in ['mean_niche_ring','mean_target_high']:
        d=(q[region]-q.mean_background).dropna()
        rows.append(dict(score=s,region=region,n_participants=len(d),median_difference=d.median(),positive_fraction=(d>0).mean(),p=stats.wilcoxon(d).pvalue))
save(bh(pd.DataFrame(rows)),'spatial_niche_participant_sensitivity.csv')
if official.exists():
    sr=[]
    for label,allowed in [('CKD_enrollment_only',['CKD']),('excluding_AKI',['CKD','DM-R'])]:
        keep=set(manifest.loc[manifest.enrollment_category.isin(allowed),'audit_participant_id'])
        for (a,b),g in part[part.audit_participant_id.isin(keep)].groupby(['var1','var2']):
            v=g.rho.dropna(); sr.append(dict(subset=label,var1=a,var2=b,n=len(v),median_rho=v.median(),positive_fraction=(v>0).mean(),p=stats.wilcoxon(v).pvalue if (v!=0).any() else 1))
    sr=pd.DataFrame(sr);sr['fdr']=sr.groupby('subset').p.transform(lambda v:multipletests(v,method='fdr_bh')[1]);save(sr,'spatial_enrollment_sensitivity.csv')
c=pd.read_csv(P/'results/bulk_ml/nephroseq_egfr_proteinuria_correlations.csv')
save(c[c.cohort.str.contains('_DN|Schmid')],'clinical_DKD_and_proteinuria_existing_results.csv')
summary=dict(n_spatial_sections=len(manifest),n_manifest_participant_ids=manifest.participant_id.nunique(),n_collapsed_participants=manifest.audit_participant_id.nunique(),diagnosis_counts=manifest.diagnosis.value_counts().to_dict(),n_discovery_donors=m.sample_id.nunique())
(O/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps(summary,ensure_ascii=False));print(pd.DataFrame(rows).to_string(index=False))
