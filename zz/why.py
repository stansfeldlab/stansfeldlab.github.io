import json,sys,collections
import numpy as np
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
for q in ('23ii','1k4c','22wn','5era'):
    p='pdb_0000'+q
    try:
        sim=p not in pend
        if sim: t=S.get(S.BUCKET+p+'/'+M.SIM)
        else:
            m=json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json')); t=S.get(S.BUCKET+p+'/'+S.BUILT+'/'+m['viewer']['path'])
        prot,named,lip,h,up,_=M.read(t.decode('utf-8','replace'))
        ca=[i for i,(_,a) in enumerate(prot) if 'CA' in dict(a)]
        g=__import__('lumen').units([prot[i][0] for i in ca],np.array([dict(prot[i][1])['CA'] for i in ca]),[named[i] for i in ca])
        cid=['-1']*len(prot)
        for n,u in enumerate(g):
            for k in u: cid[ca[k]]=str(n)
        for mid,half in M.bilayers(h,up,False):
            main=C.through(prot,cid,mid,half)
            if not main: print('RR Z|',q,'no axis path'); continue
            xyz,el=C.atoms(prot,mid)
            way=main['way']; room=np.array([1.5]*len(way))
            rows=C.facing(way,room+2.0,xyz,el)
            # residues near each height of the path
            from scipy.spatial import cKDTree
            tree=cKDTree(xyz)
            names=[(r,i) for i,(r,a) in enumerate(prot) for _ in a]
            flat=[(r,dict(a).get('CA')) for r,a in prot]
            out=[]
            for (z,n,on),pt in zip(rows,way):
                near=tree.query_ball_point(pt,7.0)
                res=collections.Counter()
                k=0
                for i,(r,a) in enumerate(prot):
                    for _ in a:
                        if k in near: res[r]+=1
                        k+=1
                out.append((round(float(z),1),n,on,round(on/max(n,1),2),[x for x,_ in res.most_common(5)]))
            best=max(range(len(out)),key=lambda i:sum(o[2] for o in out[i:i+4])/max(1,sum(o[1] for o in out[i:i+4])))
            print('RR Z|',q,'half %.0f'%half,'verdict',main['is'],main['polar'],'| most polar at z=%s'%out[best][0],out[best][4])
            print('RR P|',q,json.dumps([(o[0],o[3],o[4][:3]) for o in out[::2]]))
    except Exception as e: print('RR Z|',q,repr(e)[:90])
