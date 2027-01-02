import json,sys
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
DIRS=np.array([[np.cos(a)*np.cos(e),np.sin(a)*np.cos(e),np.sin(e)]
               for e in (-0.6,-0.2,0.2,0.6) for a in np.arange(18)*2*np.pi/18])
N=len(DIRS)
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
        nb=np.array([len(x) for x in tp.query_ball_point(lxyz,10.0)],float)         # protein atoms near each lipid atom
        nlp=np.array([len(x) for x in tl.query_ball_point(lxyz,10.0)],float)
        prox=np.zeros(nl); ray=np.zeros(nl); inside=np.zeros(nl,bool)
        for i in range(nl):
            m_=who==i; k=np.argmax(nb[m_]); idxs=np.flatnonzero(m_)
            own=(who[tl.query_ball_point(lxyz[idxs[k]],10.0)]==i).sum()
            b=nb[idxs[k]]; l=max(nlp[idxs[k]]-own,0)
            prox[i]=b/max(b+l,1.0)
            inside[i]=abs(lxyz[m_][:,2].mean())<half
            c=lxyz[idxs[k]]
            dp=np.full(N,np.inf); dl=np.full(N,np.inf)
            for arr,near,out in ((pxyz,np.array(tp.query_ball_point(c,22),int),dp),
                                 (lxyz,np.array([j for j in tl.query_ball_point(c,22) if who[j]!=i],int),dl)):
                if len(near)<2: continue
                v=arr[near]-c; pr=v@DIRS.T
                pe=np.sqrt(np.maximum((v**2).sum(1)[:,None]-pr**2,0))
                for kk in range(N):
                    ok=(pr[:,kk]>2.0)&(pr[:,kk]<22)&(pe[:,kk]<2.4)
                    if ok.any(): out[kk]=pr[ok,kk].min()
            ray[i]=(dp<dl).sum()/float(N)
        a,b_=prox[inside],ray[inside]
        r=float(np.corrcoef(a,b_)[0,1])
        agree=float(((a>0.5)==(b_>0.5)).mean())
        print('RR Q|%s|%s'%(p,json.dumps({'n':int(inside.sum()),'corr':round(r,3),'agree@0.5':round(agree,3),
              'prox_pcts':np.percentile(a,[50,75,90,97]).round(2).tolist(),
              'ray_pcts':np.percentile(b_,[50,75,90,97]).round(2).tolist(),
              'prox>0.5':int((a>0.5).sum()),'ray>0.5':int((b_>0.5).sum())})),flush=True)
    except Exception as e: print('RR N|',p,repr(e)[:80],flush=True)
