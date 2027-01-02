import json,sys,os
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
BINS=16
def profile(way,xyz,el,half):
    pts=way[:,:3]; room=way[:,3]
    rows=C.facing(pts,room,xyz,el)
    tree=cKDTree(xyz[:,:2])
    out=[]
    for (z,n,on),pt,rr in zip(rows,pts,room):
        near=np.array(tree.query_ball_point(pt[:2],14.0),int)
        near=near[np.abs(xyz[near,2]-pt[2])<3.0] if len(near) else near
        hit=np.zeros(BINS,bool)
        if len(near):
            d=xyz[near,:2]-pt[:2]; r=np.hypot(*d.T)
            keep=r>max(rr,1.0)
            if keep.any():
                a=((np.arctan2(d[keep,1],d[keep,0])+np.pi)/(2*np.pi)*BINS).astype(int)%BINS
                hit[a]=True
        out.append((float(z),int(n),int(on),int(hit.sum())))
    return out
for p in open('zz/ids.txt').read().strip().split(','):
    try:
        d=json.load(open('memprotmd/data/lumens/%s.json'%p))
        P=d.get('pore') or {}
        if not P.get('way'): print('RR N|',p,'nopath'); continue
        way=np.array([x[:4] for x in P['way']],float)
        sim=p not in pend
        if sim: t=S.get(S.BUCKET+p+'/'+M.SIM)
        else:
            m=json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json')); t=S.get(S.BUCKET+p+'/'+S.BUILT+'/'+m['viewer']['path'])
        prot,named,lip,h,up,_=M.read(t.decode('utf-8','replace'))
        mid,half=list(M.bilayers(h,up,False))[0]
        xyz,el=C.atoms(prot,mid)
        way[:,2]-=mid
        pr=profile(way,xyz,el,half)
        th=[t for t in (d.get('through') or []) if t]
        print('RR Q|%s|%s|%s'%(p,json.dumps([round(half,1),bool(d.get('channel')),th[0]['is'] if th else None,th[0].get('place') if th else None,round(P['min'],2)]),json.dumps([[round(z,1),n,on,hit] for z,n,on,hit in pr])),flush=True)
    except Exception as e: print('RR N|',p,repr(e)[:70],flush=True)
