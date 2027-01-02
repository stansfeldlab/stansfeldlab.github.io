import json,sys
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
from scipy.sparse import coo_matrix
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
for p in ['pdb_00001k4c','pdb_00002omf','pdb_00007onl','pdb_000022wn','pdb_000023ii','pdb_00005era']:
    try:
        sim=p not in pend
        if sim: t=S.get(S.BUCKET+p+'/'+M.SIM)
        else:
            m=json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json')); t=S.get(S.BUCKET+p+'/'+S.BUILT+'/'+m['viewer']['path'])
        prot,named,lip,h,up,tags=M.read(t.decode('utf-8','replace'))
        mid,half=list(M.bilayers(h,up,False))[0]
        pxyz,pel=C.atoms(prot,mid)
        who=np.array([i for i,_,_,_ in lip]); lxyz=np.array([x for _,_,_,x in lip],float); lxyz[:,2]-=mid
        nl=who.max()+1; tp=cKDTree(pxyz); tl=cKDTree(lxyz)
        out={}
        for cut in (4.0,5.0,6.0):
            pairs=np.array(list(tl.query_pairs(cut)),int)
            keep=who[pairs[:,0]]!=who[pairs[:,1]]
            a,b=who[pairs[keep,0]],who[pairs[keep,1]]
            g=coo_matrix((np.ones(len(a)),(a,b)),shape=(nl,nl))
            ncomp,cid=connected_components(g+g.T,directed=False)
            sizes=np.bincount(cid,minlength=ncomp); bulk=cid==sizes.argmax()
            touch=np.zeros(nl,bool)
            for j in tp.query_ball_point(lxyz,4.0,return_length=True).nonzero()[0]: touch[who[j]]=True
            ann=int((touch&bulk).sum()); non=int((~bulk).sum()); nontouch=int((touch&~bulk).sum())
            out['cut%.0f'%cut]={'ncomp':int(ncomp),'bulk':int(bulk.sum()),'annular':ann,
                                'non_annular(off bulk)':non,'of those touching protein':nontouch,
                                'comp sizes':sorted(sizes.tolist(),reverse=True)[:6]}
        print('RR Q|%s|%s'%(p,json.dumps(out)),flush=True)
    except Exception as e: print('RR N|',p,repr(e)[:90],flush=True)
