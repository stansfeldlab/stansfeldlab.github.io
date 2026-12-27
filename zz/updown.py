import sys,os,difflib; sys.path.insert(0,'zz')
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from broken import get,B
from sidecheck import AA
def rd(t):
    # one CA (or BB bead) per residue; phosphates
    s=[];x=[];P=[];cur=None
    for l in t.splitlines():
        if l[:4]!='ATOM' and l[:6]!='HETATM': continue
        r=l[17:20]; a=l[12:16].strip()
        if r in AA:
            if a in('CA','BB'):
                k=l[17:27]
                if a=='BB' or k!=cur: s.append(AA[r]); x.append((float(l[30:38]),float(l[38:46]),float(l[46:54]))); cur=k
        elif a in('P','P8','PO4'): P.append(float(l[46:54]))
    P=np.array(P); c=0
    if len(P)>20: m=np.median(P); c=(np.median(P[P>m])+np.median(P[P<=m]))/2
    return ''.join(s),np.array(x),c,len(P)
def nz(sa,pa,ca,sb,pb,cb):
    bl=[m for m in difflib.SequenceMatcher(None,sa,sb,autojunk=False).get_matching_blocks() if m.size>=20]
    best=None
    for m in sorted(bl,key=lambda m:-m.size)[:4]:
        # robust: grow the fit from windows, keep the frame that brings most residues together
        for st in range(m.a,m.a+m.size-19,max(20,m.size//6)):
            i=np.arange(st,min(st+60,m.a+m.size)); j=i-m.a+m.b
            p,q=pa[i],pb[j]; pc,qc=p-p.mean(0),q-q.mean(0); u,_,v=np.linalg.svd(pc.T@qc); d=np.sign(np.linalg.det(u@v)); R=u@np.diag([1,1,d])@v
            Y=(pa-p.mean(0))@R+q.mean(0); I=np.concatenate([np.arange(k.a,k.a+k.size) for k in bl]); J=I-np.concatenate([np.full(k.size,k.a-k.b) for k in bl])
            ok=(np.linalg.norm(Y[I]-pb[J],axis=1)<4); f=ok.mean()
            if best is None or f>best[0]:
                n=(np.array([0,0,1.])@R)[2]; dz=np.abs(np.abs(pa[I,2]-ca)-np.abs(pb[J,2]-cb)); best=(f,n,float(np.median(dz)),len(I))
    return best
def one(p):
    try:
        a=get(B%p+'memprotmd/dppc/structures/web_vis.pdb'); b=get(B%p+'ccd2md/dppc/web.pdb')
        if not b: return p,'NOCCD'
        sb,pb,cb,nb=rd(b); z=pb[:,2]-cb; s='ccd: n=%d above=%d below=%d core=%d'%(len(sb),(z>20).sum(),(z<-20).sum(),(abs(z)<16).sum())
        if a:
            sa,pa,ca,na=rd(a); r=nz(sa,pa,ca,sb,pb,cb)
            s+=' fit=%.2f nz=%.2f dz=%.1f m=%d sim=%d'%(*r,len(sa)) if r else ' NOFIT sim=%d'%len(sa)
        return p,s
    except Exception as x: return p,'ERR '+repr(x)[:80]
if __name__=='__main__':
    ids=sorted(set(open('zz/ccd.txt').read().split()))
    if len(sys.argv)>1: ids=['pdb_0000'+x for x in '9p1u 9ia5 7tt6 4c4v 6qgx 5ljo 28jq 1bl8 8pz1'.split()]+ids[::60]
    else: ids=ids[int(os.environ.get('K',0))::5]
    with ProcessPoolExecutor(8) as ex:
        for p,s in ex.map(one,ids,chunksize=2): print('RR',p[-4:],s,flush=True)
