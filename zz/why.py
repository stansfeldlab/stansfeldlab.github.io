import json,sys,collections
import numpy as np
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, lumen as L, connected as C
data=json.load(open('memprotmd/data/index.json')); pend=set(data['pending'])
for p in open('zz/ids.txt').read().strip().split(','):
    try:
        sim=p not in pend
        meta={} if sim else json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json') or b'{}')
        text=S.get(S.BUCKET+p+'/'+(M.SIM if sim else S.BUILT+'/'+meta['viewer']['path']))
        prot,named,lip,h,up,_=M.read(text.decode('utf-8','replace'))
        ca=[i for i,(_,x) in enumerate(prot) if 'CA' in dict(x)]
        g=L.units([prot[i][0] for i in ca],np.array([dict(prot[i][1])['CA'] for i in ca]),[named[i] for i in ca]); cid=['-1']*len(prot)
        for n,u in enumerate(g):
            for k in u: cid[ca[k]]=str(n)
        for mid,half in M.bilayers(h,up,False):
            rows=[]
            for u in g:
                x=np.array([dict(prot[ca[k]][1])['CA'] for k in u])-(0,0,mid)
                t=np.linalg.norm(x[3:]-x[:-3],axis=1) if len(x)>3 else np.array([9])
                rows.append((len(u),int(x[:,2].min()),int(x[:,2].max()),round(float((t<6.5).mean()),2),[int(v) for v in x[:,:2].mean(0)],prot[ca[u[0]]][0]))
            m=C.through(prot,cid,mid,half)
            print('RR W|%s|%s|half %.0f|main %s|%s'%(p[-4:],'sim' if sim else 'ccd2md',half,m and (m['is'],m['by'],m['polar']),json.dumps(rows)),flush=True)
    except Exception as e: print('RR W|%s|%r'%(p[-4:],e))
import difflib
p='pdb_00006zit'; t=S.get(S.BUCKET+p+'/'+M.SIM).decode(); prot,named,lip,h,up,_=M.read(t)
ca=[i for i,(_,x) in enumerate(prot) if 'CA' in dict(x)]
g=L.units([prot[i][0] for i in ca],np.array([dict(prot[i][1])['CA'] for i in ca]),[named[i] for i in ca])
for u in g: print('RR S|',len(u),''.join(S.ONE[prot[ca[k]][0]] for k in u)[:260])
