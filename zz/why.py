import json,sys
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
DIRS=np.array([[np.cos(a)*np.cos(e),np.sin(a)*np.cos(e),np.sin(e)]
               for e in (-0.5,0.0,0.5) for a in np.arange(24)*2*np.pi/24])
def hits(pt,rr,tree,arr,el=None):
    reach=rr+16.0
    near=np.array(tree.query_ball_point(pt,reach+3),int)
    d=np.full(72,np.inf); pol=np.zeros(72,bool)
    if len(near)<3: return d,pol
    v=arr[near]-pt; pr=v@DIRS.T
    pe=np.sqrt(np.maximum((v**2).sum(1)[:,None]-pr**2,0))
    for k in range(72):
        ok=(pr[:,k]>max(rr,1.0))&(pr[:,k]<reach)&(pe[:,k]<2.4)
        if not ok.any(): continue
        w=np.flatnonzero(ok); j=w[np.argmin(pr[ok,k])]
        d[k]=pr[ok,k].min()
        if el is not None: pol[k]=el[near[j]] in ('O','N')
    return d,pol
for p in open('zz/ids.txt').read().strip().split(','):
    try:
        d=json.load(open('memprotmd/data/lumens/%s.json'%p))
        P=d.get('pore') or {}
        if not P.get('way'): print('RR N|',p,'nopath',flush=True); continue
        way=np.array([x[:4] for x in P['way']],float)
        sim=p not in pend
        if sim: t=S.get(S.BUCKET+p+'/'+M.SIM)
        else:
            m=json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json')); t=S.get(S.BUCKET+p+'/'+S.BUILT+'/'+m['viewer']['path'])
        prot,named,lip,h,up,_=M.read(t.decode('utf-8','replace'))
        mid,half=list(M.bilayers(h,up,False))[0]
        pxyz,pel=C.atoms(prot,mid)
        lxyz=np.array([x for _,_,_,x in lip],float) if lip else np.zeros((0,3))
        if len(lxyz): lxyz[:,2]-=mid
        way[:,2]-=mid
        tp=cKDTree(pxyz); tl=cKDTree(lxyz) if len(lxyz) else None
        rows=[]
        for q in way:
            pd,pol=hits(q[:3],q[3],tp,pxyz,pel)
            ld=np.full(72,np.inf) if tl is None else hits(q[:3],q[3],tl,lxyz)[0]
            win=pd<ld
            rows.append([round(float(q[2]),1),round(float(q[3]),1),int(win.sum()),
                         int((ld<pd).sum()),int(pol[win].sum()),
                         round(float(ld.min()),1) if np.isfinite(ld).any() else -1])
        th=[x for x in (d.get('through') or []) if x]
        print('RR Q|%s|%s|%s'%(p,json.dumps([round(half,1),bool(d.get('channel')),th[0]['is'] if th else None]),json.dumps(rows)),flush=True)
    except Exception as e: print('RR N|',p,repr(e)[:70],flush=True)
