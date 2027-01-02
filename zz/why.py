import json,sys
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
DIRS=np.array([[np.cos(a)*np.cos(e),np.sin(a)*np.cos(e),np.sin(e)]
               for e in (-0.6,-0.2,0.2,0.6) for a in np.arange(18)*2*np.pi/18])
N=len(DIRS)
for p in ['pdb_00001k4c','pdb_00002omf','pdb_00007onl','pdb_000022wn','pdb_000023ii','pdb_00005era','pdb_00003jae']:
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
        touch=np.zeros(nl,bool)
        np.logical_or.at(touch,who,tp.query_ball_point(lxyz,4.0,return_length=True)>0)
        pairs=np.array(list(tl.query_pairs(4.0)),int)
        a,b=who[pairs[:,0]],who[pairs[:,1]]; k=a!=b; a,b=a[k],b[k]
        free=~touch; shell=np.zeros(nl,bool)
        shell[a[free[b]]]=True; shell[b[free[a]]]=True
        ann=touch&shell; non=touch&~shell
        nb=np.array([len(x) for x in tp.query_ball_point(lxyz,10.0)],float)
        def enclosure(i):
            m_=who==i; idxs=np.flatnonzero(m_); c=lxyz[idxs[np.argmax(nb[m_])]]
            dp=np.full(N,np.inf); dl=np.full(N,np.inf)
            for arr,near,out in ((pxyz,np.array(tp.query_ball_point(c,22),int),dp),
                                 (lxyz,np.array([j for j in tl.query_ball_point(c,22) if who[j]!=i],int),dl)):
                if len(near)<2: continue
                v=arr[near]-c; pr=v@DIRS.T
                pe=np.sqrt(np.maximum((v**2).sum(1)[:,None]-pr**2,0))
                for kk in range(N):
                    ok=(pr[:,kk]>2.0)&(pr[:,kk]<22)&(pe[:,kk]<2.4)
                    if ok.any(): out[kk]=pr[ok,kk].min()
            return float((dp<dl).sum())/N
        ne=[round(enclosure(i),2) for i in np.flatnonzero(non)]
        ae=[enclosure(i) for i in np.flatnonzero(ann)]
        print('RR Q|%s|%s'%(p,json.dumps({
            'non_annular':int(non.sum()),'their enclosure':sorted(ne,reverse=True),
            'truly inside (>0.65)':int(sum(1 for x in ne if x>0.65)),
            'annular enclosure 50/90/max':[round(float(np.percentile(ae,50)),2),round(float(np.percentile(ae,90)),2),round(float(np.max(ae)),2)] if ae else [],
            'annular also >0.65':int(sum(1 for x in ae if x>0.65))})),flush=True)
    except Exception as e: print('RR N|',p,repr(e)[:90],flush=True)
