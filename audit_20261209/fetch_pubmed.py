import requests,re,xml.etree.ElementTree as ET,pandas as pd
from pathlib import Path
O=(Path.cwd() / 'audit_20261209');ids=set()
(O/'sources').mkdir(parents=True, exist_ok=True)
(O/'tables').mkdir(parents=True, exist_ok=True)
for f in (O/'sources').glob('*.soft.txt'):ids.update(re.findall(r'!Series_pubmed_id = (\d+)',f.read_text(encoding='utf-8')))
ids.add('34824256')
r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',params={'db':'pubmed','id':','.join(sorted(ids)),'retmode':'xml'},timeout=40);r.raise_for_status();(O/'sources/pubmed_references.xml').write_bytes(r.content)
root=ET.fromstring(r.content);rows=[]
for a in root.findall('.//PubmedArticle'):
 pmid=a.findtext('.//MedlineCitation/PMID');title=''.join(a.find('.//ArticleTitle').itertext());doi=next((x.text for x in a.findall('.//ArticleId') if x.attrib.get('IdType')=='doi'),'')
 authors=[' '.join(filter(None,[x.findtext('LastName'),x.findtext('Initials')])) for x in a.findall('.//Author')]
 rows.append(dict(pmid=pmid,title=title,doi=doi,authors='; '.join(authors),journal=a.findtext('.//Journal/Title'),year=a.findtext('.//PubDate/Year'),url=f'https://pubmed.ncbi.nlm.nih.gov/{pmid}/',status='NCBI bibliographic metadata; human claim verification pending'))
pd.DataFrame(rows).to_csv(O/'tables/verified_reference_metadata.csv',index=False,encoding='utf-8-sig');print('references',len(rows))
