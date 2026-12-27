import sys,gzip,urllib.request,time,re,math,random
import numpy as np
from concurrent.futures import ProcessPoolExecutor
B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/%s/'
AA=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL HIE HID HIP HSD HSE HSP CYX CYM ASH GLH LYN LSN MSE'.split())
def get(u):
    for w in(1,4,10,0):
        try:
            b=urllib.request.urlopen(u,timeout=90).read(); return (gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode('latin1')
        except urllib.error.HTTPError as e:
            if e.code in(403,404): return None
        except Exception: pass
        time.sleep(w)
    return None
def read(t):
    ca=[];names=[];bond=[];cur=None;at={};lip=[];ln=set()
    def close():
        if cur and 'CA' in at:
            ca.append(at['CA']);names.append(cur[0][:3])
            m=0
            for a,b in(('N','CA'),('CA','C'),('C','O'),('CA','CB')):
                if a in at and b in at: m=max(m,math.dist(at[a],at[b]))
            bond.append(m)
    for l in t.splitlines():
        if l[:4]!='ATOM' and l[:6]!='HETATM': continue
        r=l[17:20]; a=l[12:16].strip()
        try: x=(float(l[30:38]),float(l[38:46]),float(l[46:54]))
        except ValueError: continue
        if r in AA:
            k=(r,l[21:27])
            if k!=cur: close(); cur=k; at={}
            at[a]=x
        elif a in('P','P8','PO4','P31'): lip.append(x); ln.add(l[17:21].strip())
    close()
    return np.array(ca),names,np.array(bond),np.array(lip),ln
def rms(a,b):
    a=a-a.mean(0);b=b-b.mean(0);u,s,v=np.linalg.svd(a.T@b); d=np.sign(np.linalg.det(u@v)); 
    return math.sqrt(max(0,((a**2).sum()+(b**2).sum()-2*(s[0]+s[1]+d*s[2]))/len(a)))
import itertools
def box(p,t):
    for l in t.splitlines()[:200]:
        if l[:6]=='CRYST1': return [float(l[6+9*i:15+9*i]) for i in range(3)]
    a=get(B%p+'memprotmd/dppc/structures/at.pdb') or ''
    for l in a.splitlines()[:200]:
        if l[:6]=='CRYST1': return [float(l[6+9*i:15+9*i]) for i in range(3)]
def fit(a,b):
    ca=a.mean(0);cb=b.mean(0);u,s,v=np.linalg.svd((a-ca).T@(b-cb)); d=np.sign(np.linalg.det(u@v)); r=u@np.diag([1,1,d])@v; return r,ca,cb
def one(p):
    try:
        t=get(B%p+'ccd2md/dppc/web.pdb')
        if not t: return p,'NOFILE'
        ca,nm,bd,lp,ln=read(t); n=len(ca); bx=None
        het={l[17:21].strip() for l in t.splitlines() if l[:4]=='ATOM' and l[17:20] not in AA}
        R=np.zeros((0,3)); src='-'; lens=[]
        for f in('input/%s-ready.pdb'%p,'mempro/oriented.pdb','mempro/web.pdb'):
            q=get(B%p+f)
            if not q: continue
            Q=read(q)[0]
            if len(Q)!=n: Q=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in q.splitlines() if l[:4]=='ATOM' and l[12:16].strip()=='BB'] or np.zeros((0,3)))
            lens.append(len(Q))
            if len(Q)==n: R=Q; src=f.split('/')[0]; break
        gap=int((np.linalg.norm(np.diff(ca,axis=0),axis=1)>4.6).sum())
        if len(R)!=n:
            z=ca[:,2]; core=-1
            if len(lp)>20: m=np.median(lp[:,2]); c=(np.median(lp[lp[:,2]>m,2])+np.median(lp[lp[:,2]<=m,2]))/2; core=int((np.abs(z-c)<16).sum())
            return p,'REFLEN n=%d refs=%s gaps=%d bond=%d core=%d lip=%d'%(n,lens,gap,int((bd>1.9).sum()),core,len(lp))
        from scipy.spatial import cKDTree
        best=(0,0,0,0)
        qn=read(get(B%p+f))[1]; same=sum(a==b for a,b in zip(nm,qn))/n if len(qn)==n else -1
        for a in range(0,n-30,max(1,n//120)):
            if rms(ca[a:a+30],R[a:a+30])<0.8:
                q,cr,cc=fit(R[a:a+30],ca[a:a+30]); X=(R-cr)@q+cc
                k=(cKDTree(X).query(ca)[0]<3).mean(); k2=(cKDTree(ca).query(X)[0]<3).mean()
                if min(k,k2)>best[0]: best=(min(k,k2),k,k2,a)
        jr=int((np.linalg.norm(np.diff(R,axis=0),axis=1)>4.6).sum())
        return p,'n=%d shape=%.3f names=%.2f gaps=%d refgaps=%d bond=%d ref=%s'%(n,best[0],same,gap,jr,int((bd>1.9).sum()),src)
    except Exception as e: return p,'ERR '+repr(e)[:120]
if __name__=='__main__':
    import os; ids=['pdb_0000'+x for x in open('zz/c76.txt').read().split()]
    with ProcessPoolExecutor(4) as ex:
        for p,s in ex.map(one,ids): print('RR',p[-4:],s,flush=True)
