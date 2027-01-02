import json,sys
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
from scipy.sparse import coo_matrix
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
DIRS=np.array([[np.cos(a)*np.cos(e),np.sin(a)*np.cos(e),np.sin(e)]
               for e in (-0.6,-0.2,0.2,0.6) for a in np.arange(18)*2*np.pi/18])
N=len(DIRS)
for p in ['pdb_00001k4c','pdb_00002omf','pdb_00007onl','pdb_000022wn','pdb_000023ii','pdb_00005era','pdb_00009vks']:
    try:
        d=json.load(open('memprotmd/data/lumens/%s.json'%p))
        sim=p not in pend
        if sim: t=S.get(S.BUCKET+p+'/'+M.SIM)
        else:
            m=json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json')); t=S.get(S.BUCKET+p+'/'+S.BUILT+'/'+m['viewer']['path'])
        prot,named,lip,h,up,tags=M.read(t.decode('utf-8','replace'))
        mid,half=list(M.bilayers(h,up,False))[0]
        pxyz,pel=C.atoms(prot,mid)
        who=np.array([i for i,_,_,_ in lip]); lxyz=np.array([x for _,_,_,x in lip],float); lxyz[:,2]-=mid
        nl=who.max()+1
        tp=cKDTree(pxyz); tl=cKDTree(lxyz)
        # lipid-lipid contact graph at 4.5 A between different lipids
        pairs=np.array(list(tl.query_pairs(4.5)),int)
        keep=who[pairs[:,0]]!=who[pairs[:,1]]
        a,b=who[pairs[keep,0]],who[pairs[keep,1]]
        g=coo_matrix((np.ones(len(a)),(a,b)),shape=(nl,nl))
        ncomp,cid=connected_components(g+g.T,directed=False)
        big=np.bincount(cid).argmax(); bulk=cid==big
        # per-lipid: share of rays that meet protein before another lipid
        share=np.zeros(nl)
        for i in range(nl):
            pts=lxyz[who==i]
            c=pts.mean(0); hitp=0
            near_p=np.array(tp.query_ball_point(c,22),int)
            near_l=np.array([j for j in tl.query_ball_point(c,22) if who[j]!=i],int)
            for arr,near in ((pxyz,near_p),(lxyz,near_l)):
                pass
            dp=np.full(N,np.inf); dl=np.full(N,np.inf)
            for arr,near,out in ((pxyz,near_p,dp),(lxyz,near_l,dl)):
                if len(near)<2: continue
                v=arr[near]-c; pr=v@DIRS.T
                pe=np.sqrt(np.maximum((v**2).sum(1)[:,None]-pr**2,0))
                for k in range(N):
                    ok=(pr[:,k]>2.0)&(pr[:,k]<22)&(pe[:,k]<2.4)
                    if ok.any(): out[k]=pr[ok,k].min()
            share[i]=(dp<dl).sum()/float(N)
        inside=np.abs([lxyz[who==i][:,2].mean() for i in range(nl)])<half
        band=np.digitize(share,[0.25,0.60])
        print('RR Q|%s|%s'%(p,json.dumps({'lipids':int(nl),'bulkcomp':int(bulk.sum()),'ncomp':int(ncomp),
            'bulk(<.25)':int(((band==0)&inside).sum()),'annular(.25-.60)':int(((band==1)&inside).sum()),
            'nonannular(>.60)':int(((band==2)&inside).sum()),
            'nonann_offbulk':int(((band==2)&inside&~bulk).sum()),
            'call':(d.get('pore') or {}).get('kind') or str((d.get('through') or [{}])[0].get('is') if d.get('through') else None)})),flush=True)
    except Exception as e: print('RR N|',p,repr(e)[:90],flush=True)
