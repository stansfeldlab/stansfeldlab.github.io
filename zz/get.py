import json,urllib.request,gzip,re
from concurrent.futures import ThreadPoolExecutor
B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/%s/mempro/info_rank_1.txt'
ids=json.load(open('memprotmd/data/index.json'))['pending']
def one(p):
    for _ in range(3):
        try:
            b=urllib.request.urlopen(B%p,timeout=45).read(); t=(gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode('utf-8','replace')
            m=re.search(r'Potential Energy \(rel\): (\S+)',t); c='Curvature' in t
            return (p,float(m.group(1)) if m else None,c)
        except Exception: pass
    return (p,None,None)
with ThreadPoolExecutor(32) as ex: out=list(ex.map(one,ids))
pos=[(p,e) for p,e,c in out if e is not None and e>0 and not c]
print('RR total',len(out),'read',sum(1 for _,e,_ in out if e is not None),'curved',sum(1 for _,_,c in out if c),'positive and flat',len(pos))
pos.sort(key=lambda x:-x[1]); print('RR worst',[(p[-4:],round(e)) for p,e in pos[:25]])
json.dump([p for p,_ in pos],open('pos.json','w'))
