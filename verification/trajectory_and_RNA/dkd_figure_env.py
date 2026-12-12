import sys,csv,struct,zlib
from pathlib import Path
out=Path(sys.argv[1]); out.mkdir(exist_ok=True, parents=True)
rows=[]
for fn in Path('results').rglob('*.png'):
    with fn.open('rb') as f:
        if f.read(8)!=b'\x89PNG\r\n\x1a\n':continue
        while True:
            hdr=f.read(8)
            if len(hdr)!=8:break
            n,kind=struct.unpack('>I4s',hdr)
            if kind==b'tEXt':
                k,v=f.read(n).split(b'\0',1)
                if k==b'Software':rows.append((fn.as_posix(),v.decode('latin1')))
            else:f.seek(n,1)
            f.read(4)
            if kind==b'IEND':break
with (out/'figure_software_metadata.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f);w.writerow(['file','recorded_software']);w.writerows(rows)
print({s:sum(v==s for _,v in rows) for _,s in rows})
