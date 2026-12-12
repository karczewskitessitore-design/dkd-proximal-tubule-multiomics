import requests,json,pandas as pd
from pathlib import Path
O=(Path.cwd() / 'audit_20261209')
(O/'sources').mkdir(parents=True, exist_ok=True)
(O/'tables').mkdir(parents=True, exist_ok=True)
manifest = Path('data/spatial/KPMP_Visium/KPMP_Visium_DKD_samples.csv')
m = pd.read_csv(manifest)
ids = sorted(m.participant_id.astype(str).str.replace(r'-[CM]$', '', regex=True).unique())
results = []
for start in range(0,len(ids),10):
 batch=ids[start:start+10]
 query='query { '+ ' '.join('p'+str(i)+': participantSummaryDataset(redcapId: '+json.dumps(s)+'){ enrollmentCategory redcapId adjudicatedCategory }' for i,s in enumerate(batch))+' }'
 r=requests.post('https://atlas.kpmp.org/graphql',json={'query':query},timeout=40);r.raise_for_status();j=r.json()
 (O/'sources'/f'kpmp_diagnoses_{start}.json').write_text(json.dumps(j,indent=2),encoding='utf-8')
 for i,s in enumerate(batch):results.append(dict(requested_id=s,**((j.get('data') or {}).get('p'+str(i)) or {})))
df=pd.DataFrame(results);df.to_csv(O/'tables/kpmp_official_diagnoses.csv',index=False,encoding='utf-8-sig');print(df.to_string(index=False))
