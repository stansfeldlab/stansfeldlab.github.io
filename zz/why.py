import json,sys
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
DIRS=np.array([[np.cos(a)*np.cos(e),np.sin(a)*np.cos(e),np.sin(e)]
               for e in (-0.5,0.0,0.5) for a in np.arange(24)*2*np.pi/24])
for p in ['pdb_00005era','pdb_000022wn','pdb_00001k4c','pdb_00007onl']:
    try:
        d=json.load(open('memprotmd/data/lumens/%s.json'%p))
        way=np.array([x[:4] for x in (d.get('pore') or {}).get('way') or []],float)
        sim=p not in pend
        if sim: t=S.get(S.BUCKET+p+'/'+M.SIM)
        else:
            m=json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json')); t=S.get(S.BUCKET+p+'/'+S.BUILT+'/'+m['viewer']['path'])
        prot,named,lip,h,up,_=M.read(t.decode('utf-8','replace'))
        mid,half=list(M.bilayers(h,up,False))[0]
        pxyz,pel=C.atoms(prot,mid)
        lxyz=np.array([x for _,_,_,x in lip],float); lxyz[:,2]-=mid
        way[:,2]-=mid
        tp,tl=cKDTree(pxyz),cKDTree(lxyz)
        rows=[]
        for q in way[::max(1,len(way)//18)]:
            pt,rr=q[:3],q[3]; reach=rr+16.0
            got=[]
            for name,tree,arr in (('P',tp,pxyz),('L',tl,lxyz)):
                near=np.array(tree.query_ball_point(pt,reach+3),int)
                dist=np.full(72,np.inf)
                if len(near)>2:
                    v=arr[near]-pt; pr=v@DIRS.T
                    pe=np.sqrt(np.maximum((v**2).sum(1)[:,None]-pr**2,0))
                    for k in range(72):
                        ok=(pr[:,k]>max(rr,1.0))&(pr[:,k]<reach)&(pe[:,k]<2.4)
                        if ok.any(): dist[k]=pr[ok,k].min()
                got.append(dist)
            pd,ld=got
            rows.append([round(float(q[2]),1),round(float(rr),1),
                         int((pd<ld).sum()),int((ld<pd).sum()),int((np.isinf(pd)&np.isinf(ld)).sum()),
                         round(float(np.min(ld)),1) if np.isfinite(ld).any() else -1])
        print('RR Q|%s|%s|%s'%(p,json.dumps([round(half,1),len(way),len(lxyz)]),json.dumps(rows)),flush=True)
    except Exception as e: print('RR N|',p,repr(e)[:80],flush=True)
