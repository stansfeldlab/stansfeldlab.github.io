import json,random,sys,urllib.request,collections
sys.path.insert(0,'.github/memprotmd')
import snapshot as S
from concurrent.futures import ThreadPoolExecutor
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending']); ids=[r[0] for r in idx['pdb']]
def head(u):
    try:
        r=urllib.request.Request(u,method='HEAD')
        with urllib.request.urlopen(r,timeout=30) as f: return int(f.headers.get('Content-Length') or 0)
    except Exception: return 0
def one(p):
    base=S.BUCKET+p+'/'
    root=S.get(base+'metadata.json')
    if not root: return None
    root=json.loads(root); tot=collections.Counter(); files=0
    for name,ref in (root.get('datasets') or {}).items():
        m=S.get(base+ref['metadata'])
        if not m: continue
        m=json.loads(m)
        fs=m.get('files') or []
        if fs and isinstance(fs[0],dict) and ('size' in fs[0] or 'bytes' in fs[0]):
            for f in fs: tot[name]+=int(f.get('size') or f.get('bytes') or 0); files+=1
        else:
            paths=[f if isinstance(f,str) else (f.get('path') or '') for f in fs]
            with ThreadPoolExecutor(8) as ex:
                for s in ex.map(head,[base+name+'/'+q for q in paths if q]): tot[name]+=s; files+=1
    return p,dict(tot),files,('ccd2md' if p in pend else 'sim')
random.seed(4); sample=random.sample([i for i in ids if i in pend],25)+random.sample([i for i in ids if i not in pend],25)
with ThreadPoolExecutor(6) as ex:
    rows=[r for r in ex.map(one,sample) if r]
by=collections.defaultdict(list)
for p,t,f,kind in rows:
    by[kind].append(sum(t.values()))
    print('RR E|',p,kind,f,{k:round(v/1e6,1) for k,v in t.items()})
for k,v in by.items():
    print('RR S|',k,'n',len(v),'mean MB',round(sum(v)/len(v)/1e6,1),'median MB',round(sorted(v)[len(v)//2]/1e6,1))
print('RR T| pending',len(pend),'simulated',len(ids)-len(pend))
