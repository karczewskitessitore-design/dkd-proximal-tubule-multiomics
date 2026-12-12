"""From the project root run: python dkd_state_score_check.py <output directory>."""
import csv,sys,itertools,statistics
from pathlib import Path
out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
def read(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(name,rows):
    with (out/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def exact_signed_p(values):
    obs=[v for v in values if v!=0]
    mags=[abs(v) for v in obs]; n=len(obs)
    ranks=[1+sum(x<m for x in mags)+(sum(x==m for x in mags)-1)*.5 for m in mags]
    stat=abs(sum((1 if v>0 else -1)*r for v,r in zip(obs,ranks)))
    exceed=sum(abs(sum(s*r for s,r in zip(signs,ranks)))>=stat for signs in itertools.product([-1,1],repeat=n))
    return exceed/2**n
ds=read('results/regulon_drug/gse195460_pt_subpopulation_scores.csv')
pairs={}
for row in ds:pairs.setdefault(row['sample_id'],{})[row['pt_state']]=row
fields=['SenMayo_Score','Lipid_Perox_Score','Fibrosis_Score']
res=[]
for group,inds in [('Full',list(pairs)),('Nonshared',['Control4','Control5','Control6','DN4','DN5'])]:
    rows=[]
    for fld in fields:
        dif=[float(pairs[x]['PT_Injured'][fld])-float(pairs[x]['PT_Healthy'][fld]) for x in inds]
        rows.append(dict(sample_set=group,score=fld,n=len(dif),n_positive=sum(v>0 for v in dif),mean_difference=statistics.mean(dif),median_difference=statistics.median(dif),p=exact_signed_p(dif)))
    ordered=sorted(rows,key=lambda r:r['p'])
    for i,r in enumerate(ordered):r['BH_q']=min(1.,min(len(rows)*q['p']/j for j,q in enumerate(ordered[i:],start=i+1)))
    res.extend(rows)
write('external_paired_state_scores.csv',res)
for r in res:print(r)
de=read('results/regulon_drug/gse195460_pt_injured_vs_healthy_deg.csv')
sig=[r for r in de if float(r['fdr'])<.05]
print('genes in table',len(de),'positive',sum(float(r['t_stat'])>0 for r in sig),'negative',sum(float(r['t_stat'])<0 for r in sig))
