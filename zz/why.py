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
for p in ['pdb_00001k4c','pdb_00002omf','pdb_00007onl','pdb_000022wn','pdb_000023ii','pdb_00005era','pdb_00009ot0','pdb_00006k6k']:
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
        share=np.zeros(nl); buried=np.zeros(nl)
        cnt=np.array([len(x) for x in tp.query_ball_point(lxyz,10.0)],float)   # protein atoms near each lipid atom
        for i in range(nl):
            m=who==i; pts=lxyz[m]
            buried[i]=cnt[m].max()
            c=pts[np.argmax(cnt[m])]                      # the lipid's most buried atom
            dp=np.full(N,np.inf); dl=np.full(N,np.inf)
            near_p=np.array(tp.query_ball_point(c,22),int)
            near_l=np.array([j for j in tl.query_ball_point(c,22) if who[j]!=i],int)
            for arr,near,out in ((pxyz,near_p,dp),(lxyz,near_l,dl)):
                if len(near)<2: continue
                v=arr[near]-c; pr=v@DIRS.T
                pe=np.sqrt(np.maximum((v**2).sum(1)[:,None]-pr**2,0))
                for k in range(N):
                    ok=(pr[:,k]>2.0)&(pr[:,k]<22)&(pe[:,k]<2.4)
                    if ok.any(): out[k]=pr[ok,k].min()
            share[i]=(dp<dl).sum()/float(N)
        inside=np.abs([lxyz[who==i][:,2].mean() for i in range(nl)])<half
        q=np.percentile(share[inside],[50,75,90,97]).round(2).tolist()
        out={'lipids':int(nl),'ncomp':int(ncomp),'in_membrane':int(inside.sum()),
             'share_pcts_50_75_90_97':q,
             'touching(>0.15)':int(((share>0.15)&inside).sum()),
             'wrapped(>0.50)':int(((share>0.50)&inside).sum()),
             'wrapped(>0.70)':int(((share>0.70)&inside).sum()),
             'offbulk':int((inside&~bulk).sum()),
             'maxshare':round(float(share[inside].max()),2),
             'buried90':float(np.percentile(buried[inside],90))}
        print('RR Q|%s|%s'%(p,json.dumps(out)),flush=True)
    except Exception as e: print('RR N|',p,repr(e)[:90],flush=True)
