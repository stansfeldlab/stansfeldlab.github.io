import sys,os,random,collections; sys.path.insert(0,'zz')
import numpy as np
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
from broken import get,B,AA
TIP={'ARG':'CZ','LYS':'NZ','ASP':'CG','GLU':'CD','ASN':'CG','GLN':'CD'}
def one(p):
    try:
        t=get(B%p+'memprotmd/dppc/structures/web_vis.pdb')
        if not t: return p,'NOFILE'
        tip=[];ty=[];ca=[];cn=[];P=[];T=[];ln=collections.Counter()
        for l in t.splitlines():
            if l[:4]!='ATOM' and l[:6]!='HETATM': continue
            a=l[12:16].strip(); r=l[17:20]
            if r in AA:
                if a=='CA': ca.append((float(l[30:38]),float(l[38:46]),float(l[46:54]))); cn.append(r)
                elif TIP.get(r)==a: tip.append((float(l[30:38]),float(l[38:46]),float(l[46:54]))); ty.append(r)
            elif a[0]=='P' or a[0]=='C':
                x=(float(l[30:38]),float(l[38:46]),float(l[46:54]))
                (P if a[0]=='P' else T).append(x)
        P=np.array(P); T=np.array(T); ca=np.array(ca); tip=np.array(tip)
        if len(P)<20 or not len(tip): return p,'NOLIP %d'%len(P)
        m=np.median(P[:,2]); up=np.median(P[P[:,2]>m,2]); lo=np.median(P[P[:,2]<=m,2]); c=(up+lo)/2
        T=T[abs(T[:,2]-c)<14]; k=abs(tip[:,2]-c)<10; tp=tip[k]; tt=np.array(ty)[k]
        n=cKDTree(T).query_ball_point(tp,6,return_length=True) if len(tp) else np.zeros(0)
        ch=np.isin(tt,['ARG','LYS','ASP','GLU']); e=n>=6
        kc=abs(ca[:,2]-c)<10; nl=cKDTree(T).query_ball_point(ca[kc],8,return_length=True) if kc.any() else np.zeros(0); exp=int((nl>=6).sum())
        hyd=np.isin(np.array(cn)[kc],['LEU','ILE','VAL','PHE','MET','ALA','TRP','TYR','GLY','CYS'])
        return p,'n=%d core=%d lipfacing=%d charged=%d polar=%d hyd=%.2f th=%.0f'%(len(ca),int(kc.sum()),exp,int((e&ch).sum()),int((e&~ch).sum()),(hyd&(nl>=6)).sum()/max(1,exp),up-lo)
    except Exception as x: return p,'ERR '+repr(x)[:80]
if __name__=='__main__':
    ids=open('zz/sim.txt').read().split()
    if len(sys.argv)>1: random.seed(5); ids=['pdb_0000'+x for x in '7tsz 1bl8 5d0o 6mmb 2rh1 3emo 1qj8 7ttc 7tt4 5ljo 9dni 9zez 5ekq 4k3b'.split()]+random.sample(ids,60)
    else: ids=ids[int(os.environ.get('K',0))::5]
    with ProcessPoolExecutor(8) as ex:
        for p,s in ex.map(one,ids,chunksize=4): print('RR',p[-4:],s,flush=True)
