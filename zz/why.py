import json,sys,collections
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
for q in ('23ii','1k4c','22wn'):
    p='pdb_0000'+q
    try:
        d=json.load(open('memprotmd/data/lumens/%s.json'%p))
        way=np.array([x[:4] for x in (d.get('pore') or {}).get('way',[])],float)
        if not len(way): print('RR Z|',q,'no stored path'); continue
        sim=p not in pend
        if sim: t=S.get(S.BUCKET+p+'/'+M.SIM)
        else:
            m=json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json')); t=S.get(S.BUCKET+p+'/'+S.BUILT+'/'+m['viewer']['path'])
        prot,named,lip,h,up,_=M.read(t.decode('utf-8','replace'))
        mid,half=list(M.bilayers(h,up,False))[0]
        xyz,el=C.atoms(prot,mid)
        pts=way[:,:3]-(0,0,mid); room=way[:,3]
        rows=C.facing(pts,room,xyz,el)
        tree=cKDTree(xyz)
        res=[]
        k=0; owner=[]
        for r,a in prot:
            for _ in a: owner.append(r)
        owner=np.array(owner)
        prof=[]
        for (z,n,on),pt,rr in zip(rows,pts,room):
            near=tree.query_ball_point(pt,rr+4.0)
            c=collections.Counter(owner[near].tolist())
            # how enclosed: of 16 directions in the plane, how many have protein within 14 A
            ang=np.arange(16)*2*np.pi/16
            hit=0
            for a_ in ang:
                dirv=np.array([np.cos(a_),np.sin(a_),0])
                proj=(xyz-pt)@dirv
                perp=np.linalg.norm((xyz-pt)-np.outer(proj,dirv),axis=1)
                if np.any((proj>rr)&(proj<14)&(perp<3.5)): hit+=1
            prof.append((round(float(z),1),round(on/max(n,1),2),n,hit,[x for x,_ in c.most_common(3)]))
        pol=[x for x in prof if abs(x[0])<=half-9]
        best=max(range(len(pol)),key=lambda i:sum(o[1]*o[2] for o in pol[i:i+3])/max(1,sum(o[2] for o in pol[i:i+3]))) if pol else None
        print('RR Z|',q,'half %.0f'%half,'| most polar:',pol[best][:2],pol[best][4] if best is not None else '','| enclosure median %d/16 in core'%np.median([o[3] for o in pol]) if pol else '')
        print('RR P|',q,json.dumps(prof[::2]))
    except Exception as e: print('RR Z|',q,repr(e)[:100])
