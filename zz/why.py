import json,sys
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
BINS=np.linspace(0,1,21)
for p in open('zz/ids.txt').read().strip().split(','):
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
        nb=np.array([len(x) for x in tp.query_ball_point(lxyz,10.0)],float)
        nlp=np.array([len(x) for x in tl.query_ball_point(lxyz,10.0)],float)
        sh=[]
        for i in np.flatnonzero(touch):
            m_=who==i; idxs=np.flatnonzero(m_); k=idxs[np.argmax(nb[m_])]
            own=sum(1 for j in tl.query_ball_point(lxyz[k],10.0) if who[j]==i)
            b=nb[k]; l=max(nlp[k]-own,0)
            sh.append(b/max(b+l,1.0))
        sh=np.array(sh)
        print('RR Q|%s|%s|%s'%(p,json.dumps([int(nl),int(touch.sum())]),
              json.dumps(np.histogram(sh,BINS)[0].tolist())),flush=True)
    except Exception as e: print('RR N|',p,repr(e)[:60],flush=True)
