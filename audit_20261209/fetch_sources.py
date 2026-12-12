from pathlib import Path
import requests, json
out=(Path.cwd() / 'audit_20261209')/'sources'; out.mkdir(parents=True, exist_ok=True)
log=[]
for acc in ['GSE183456','GSE131882','GSE195460','GSE30528','GSE30529','GSE96804','GSE104954']:
    url=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=all&form=text&view=full'
    try:
        r=requests.get(url,timeout=50); r.raise_for_status()
        (out/f'{acc}.soft.txt').write_text(r.text,encoding='utf-8')
        log.append(dict(accession=acc,url=url,status=r.status_code,bytes=len(r.content)))
    except Exception as e: log.append(dict(accession=acc,url=url,error=str(e)))
(out/'retrieval_log.json').write_text(json.dumps(log,indent=2),encoding='utf-8')
print(json.dumps(log,indent=2))
