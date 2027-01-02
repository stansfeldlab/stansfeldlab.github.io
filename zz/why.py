import json,sys
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
# rays: 24 round, at three elevations
DIRS=np.array([[np.cos(a)*np.cos(e),np.sin(a)*np.cos(e),np.sin(e)]
               for e in (-0.5,0.0,0.5) for a in np.arange(24)*2*np.pi/24])
def look(pt,rr,xyz,el,tree):
    reach=rr+16.0
    near=np.array(tree.query_ball_point(pt,reach+3),int)
    if len(near)<3: return [0,0,0,0,0,0]
    v=xyz[near]-pt
    proj=v@DIRS.T
    perp=np.sqrt(np.maximum((v**2).sum(1)[:,None]-proj**2,0))
    band=[0,0,0,0]; seen=0; pol=0
    for k in range(DIRS.shape[0]):
        ok=(proj[:,k]>max(rr,1.0))&(proj[:,k]<reach)&(perp[:,k]<2.4)
        if not ok.any(): continue
        w=np.flatnonzero(ok); j=near[w[np.argmin(proj[ok,k])]]
        d=proj[ok,k].min()-rr
        band[min(3,int(d//4))]+=1           # wall within 4, 8, 12, 16 A of the path surface
        seen+=1; pol+= el[j] in ('O','N')
    return band+[seen,pol]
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
        xyz,el=C.atoms(prot,mid); way[:,2]-=mid
        tree=cKDTree(xyz)
        rows=[]
        for q in way:
            b=look(q[:3],q[3],xyz,el,tree)
            rows.append([round(float(q[2]),1),round(float(q[3]),2)]+b)
        th=[t for t in (d.get('through') or []) if t]
        print('RR Q|%s|%s|%s'%(p,json.dumps([round(half,1),bool(d.get('channel')),th[0]['is'] if th else None,round(P['min'],2)]),json.dumps(rows)),flush=True)
    except Exception as e: print('RR N|',p,repr(e)[:70],flush=True)
