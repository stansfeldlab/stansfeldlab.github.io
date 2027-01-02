import json,sys,gzip,base64
from multiprocessing import Pool
import numpy as np
from scipy.spatial import cKDTree
sys.path[:0]=['.github/memprotmd','zz']
import memplug as M, snapshot as S, connected as C, flood as F
SETS,FR=json.load(open('zz/sets.json'))
PIC={'2db4','1k4c','7onl','22wn','23ii','1j4n'}
def one(p):
    out=[]
    try:
        src,way=FR[p]; double=False
        if src=='sim': t=S.get(S.BUCKET+p+'/'+M.SIM)
        else:
            m=json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json')); double=S.shape(m)=='double'
            t=S.get(S.BUCKET+p+'/'+S.BUILT+'/'+m['viewer']['path'])
        prot,named,lip,h,up,tags=M.read(t.decode('utf-8','replace'))
        for b,(mid,half) in enumerate(M.bilayers(h,up,double)):
            X,el=C.atoms(prot,mid); X=np.asarray(X,float)
            keep=np.abs(h-mid)<half+12
            w0=np.array([q[0] for q in lip]); L0=np.array([q[3] for q in lip],float); L0[:,2]-=mid
            ids=np.flatnonzero(keep); mp=-np.ones(len(h),int); mp[ids]=range(len(ids))
            k=mp[w0]>=0; who=mp[w0][k]; L=L0[k]; nl=len(ids)
            ca=np.array([dict(a)['CA'] for _,a in prot if 'CA' in dict(a)],float); ca[:,2]-=mid
            touch,peel,enc=F.classes(X,who,L,nl); fl=F.flood(X,who,L,nl,half)
            core=ca[np.abs(ca[:,2])<12]; ax=core[:,:2].mean(0); d=core[:,:2]-ax; r=np.hypot(*d.T); s=((np.arctan2(d[:,1],d[:,0])+np.pi)/(2*np.pi)*12).astype(int)%12
            rin=[r[s==i].min() for i in range(12) if (s==i).any()]; rout=[r[s==i].max() for i in range(12) if (s==i).any()]
            u=np.abs(L[:,2])<half; n=np.maximum(np.bincount(who[u],minlength=nl),1)
            cx=np.c_[[np.bincount(who[u],weights=L[u,i],minlength=nl)/n for i in(0,1)]].T-ax; rl=np.hypot(*cx.T)
            rows=[[int(touch[i]),int(peel[i]),round(float(enc[i]),2)]+[round(float(x),2) for x in fl[i]]+[round(float(rl[i]),1)] for i in range(nl) if touch[i] or fl[i].max()>0]
            out.append('RR Q|%s|%s|%s'%(p,json.dumps([b,nl,round(half,1),C.crossings(ca[:,2]),len(rin),round(float(np.median(rin)),1),round(float(min(rin)),1),round(float(np.median(rout)),1)]),json.dumps(rows)))
            if way:
                W=np.array([q[:4] for q in way],float); W[:,2]-=mid; W=W[np.abs(W[:,2])<half-6]; D=F.cKDTree(X).query(W[:,:3])[0]
                lt=cKDTree(L).query(W[:,:3])[0]
                out.append('RR P|%s|%d|n %d nearest protein %.1f nearest lipid %.1f median radius %.1f'%(p,b,len(W),np.median(D),np.median(lt),np.median(W[:,3])))
            if p[-4:] in PIC or p[-4:]=='22wn':
                s_=base64.b64encode(gzip.compress(json.dumps([X.round(1).tolist(),who.tolist(),L.round(1).tolist()]).encode())).decode()
                out+=['RR D|%s|%d|%s'%(p[-4:],i,s_[j:j+6000]) for i,j in enumerate(range(0,len(s_),6000))]
    except Exception as e: out.append('RR N| %s %r'%(p,e))
    return '\n'.join(out)
if __name__=='__main__':
    todo=list(dict.fromkeys(p for g in('ring','helix','barrel8','set') for p in SETS[g]))
    with Pool(4) as P:
        for o in P.imap_unordered(one,todo): print(o,flush=True)
