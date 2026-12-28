import json,os,sys,urllib.request,gzip,difflib,functools
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path.insert(0,'tools/memprotmd-systems'); import kincheck,sidecheck
B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/'
@functools.lru_cache(400)
def ca(k,p):
    f=f'/tmp/{k}.pdb'
    if not os.path.exists(f):
        for a in range(4):
            try: b=urllib.request.urlopen(B+k+('/ccd2md/dppc/web.pdb' if p else '/memprotmd/dppc/structures/web_vis.pdb'),timeout=120).read(); break
            except Exception:
                if a==3: raise
        open(f,'wb').write(gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b)
    s,x=sidecheck.ca(f); os.remove(f); return s[:1800],x[:1800]
def one(j):
    k,fl,p,refs=j; v=[]
    try: me=ca(k,p)
    except Exception as e: return k,'ERR '+str(e)[:40]
    for r,side,rp in refs:
        try: ot=ca(r,rp)
        except Exception: continue
        sidecheck_ca=kincheck.sidecheck.ca; kincheck.sidecheck.ca=lambda q:q
        nz,n=kincheck.chain_normal(me,ot); kincheck.sidecheck.ca=sidecheck_ca
        if nz is None or n<60 or abs(nz)<.6: continue
        v.append((r[8:],(1 if side=='+' else -1)*(1 if nz>0 else -1),round(nz,2),n))
    if not v: return k,'none'
    s={x[1] for x in v}
    return k,('mixed' if len(s)>1 else 'down' if (s.pop()>0)!=bool(fl) else 'up'),v,fl,p
J=json.load(open('zz/kin.json')); K=int(os.environ['K']); J=sorted(J,key=lambda j:j[3][0][0]); n=len(J); J=J[n*K//8:n*(K+1)//8]
if __name__=='__main__':
    with ProcessPoolExecutor(4) as p: R=list(p.map(one,J,chunksize=12))
    import collections; print('RR count',K,dict(collections.Counter(r[1][:5] for r in R)))
    for r in R:
        if r[1] in('down','mixed'): print('RR',json.dumps(r))
        elif r[1]=='up': print('UU',r[0][8:],r[4])
