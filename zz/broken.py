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
def one(p):
    try:
        t=get(B%p+'memprotmd/dppc/structures/web_vis.pdb')
        if not t: return p,'NOFILE'
        ca,nm,bd,lp,ln=read(t); n=len(ca)
        if n<10: return p,'NOPROT %d'%n
        r=get(B%p+'input/%s-ready.pdb'%p); R=read(r) if r else None
        rm=-1;loc=-1
        if R is not None and len(R[0])==n:
            rm=rms(ca,R[0]); 
            k=4; a=np.linalg.norm(ca[k:]-ca[:-k],axis=1); b=np.linalg.norm(R[0][k:]-R[0][:-k],axis=1); loc=float((np.abs(a-b)>8).mean())
        z=ca[:,2]
        if len(lp)>20:
            m=np.median(lp[:,2]); up=np.median(lp[lp[:,2]>m,2]); lo=np.median(lp[lp[:,2]<=m,2]); c=(up+lo)/2; th=up-lo
            core=int((np.abs(z-c)<min(th/2,20)*0.8).sum()); ab=int((z>up).sum()); be=int((z<lo).sum())
        else: c=th=0;core=ab=be=-1
        return p,'n=%d ref=%d rmsd=%.1f loc=%.3f bond=%d maxb=%.1f core=%d above=%d below=%d th=%.0f lip=%d off=%.0f'%(n,len(R[0]) if R else -1,rm,loc,int((bd>1.9).sum()),bd.max() if n else 0,core,ab,be,th,len(lp),z.mean()-c)
    except Exception as e: return p,'ERR '+repr(e)[:80]
if __name__=='__main__':
    ids=open('zz/sim.txt').read().split()
    import os; ids=ids[int(os.environ.get('K',0))::4] if len(sys.argv)<2 else ids
    if len(sys.argv)>1:
        random.seed(3); ids=['pdb_00006mmb','pdb_00001bl8','pdb_00007f2o','pdb_00009zez','pdb_00002rh1']+random.sample(ids,60)
        t=get(B%ids[0]+'memprotmd/dppc/structures/web_vis.pdb').splitlines(); import collections
        print('RR names',collections.Counter(l[17:21] for l in t if l[:4]=='ATOM' and l[17:20] not in AA).most_common(8),[l for l in t if l[:4]=='ATOM' and l[17:20] not in AA][:3])
    t0=time.time()
    with ProcessPoolExecutor(8) as ex:
        for p,s in ex.map(one,ids,chunksize=4): print('RR',p[-4:],s,flush=True)
    print('RR time %.0f'%(time.time()-t0))
