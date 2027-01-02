import json,sys
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
for p in ['pdb_00001k4c','pdb_00002omf','pdb_00007onl','pdb_000022wn','pdb_000023ii','pdb_00005era','pdb_00001j4n','pdb_00003jae']:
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
        # touching the protein: any heavy atom within 4 A
        nprot=tp.query_ball_point(lxyz,4.0,return_length=True)
        touch=np.zeros(nl,bool)
        np.logical_or.at(touch,who,nprot>0)
        out={}
        for cut in (4.0,5.0):
            pairs=np.array(list(tl.query_pairs(cut)),int)
            a,b=who[pairs[:,0]],who[pairs[:,1]]
            k=a!=b; a,b=a[k],b[k]
            # a lipid is annular if it touches protein AND neighbours a lipid that does not
            free=~touch
            nextfree=np.zeros(nl,bool)
            nextfree[a[free[b]]]=True; nextfree[b[free[a]]]=True
            ann=touch&nextfree; non=touch&~nextfree
            # how deep do the non-annular ones sit
            deep=[int(nprot[who==i].max()) for i in np.flatnonzero(non)]
            out['cut%.0f'%cut]={'lipids':int(nl),'bulk':int(free.sum()),'annular':int(ann.sum()),
                'non_annular':int(non.sum()),'their protein contacts':sorted(deep,reverse=True)[:8]}
        print('RR Q|%s|%s'%(p,json.dumps(out)),flush=True)
    except Exception as e: print('RR N|',p,repr(e)[:90],flush=True)
