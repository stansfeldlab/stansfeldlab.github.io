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
def cg(t):
    out=[];nb=[];last=None
    for l in t.splitlines():
        if l[:4]=='ATOM' or l[:6]=='HETATM':
            a=l[12:16].strip(); r=l[17:20]
            if r in AA:
                x=(float(l[30:38]),float(l[38:46]),float(l[46:54]))
                if a in('BB','B','BN0','BAS','BB1','CA') : out.append(x)
            elif a.startswith('PO4') : nb.append(x if False else (float(l[30:38]),float(l[38:46]),float(l[46:54])))
    return np.array(out),np.array(nb)
def tie(ca,R):
    n=len(ca); sr=np.linalg.norm(np.diff(R,axis=0),axis=1); d=np.abs(np.linalg.norm(ca[4:]-ca[:-4],axis=1)-np.linalg.norm(R[4:]-R[:-4],axis=1))
    return rms(ca,R),int((d>8).sum())
def one(a):
    p,g=a; p='pdb_0000'+p
    try:
        t=get(B%p+'memprotmd/dppc/structures/web_vis.pdb'); ca=read(t)[0]; n=len(ca); R=read(get(B%p+'input/%s-ready.pdb'%p))[0]
        c=get(B%p+'memprotmd/dppc/structures/cg.pdb'); C,L=cg(c)
        ex=[l for l in c.splitlines() if l[:4]=='ATOM'][:2]
        if len(C)!=n or len(R)!=n: return p,g+' LEN at=%d cg=%d ref=%d %s'%(n,len(C),len(R),ex)
        core=-1
        if len(L)>20:
            m=np.median(L[:,2]); mid=(np.median(L[L[:,2]>m,2])+np.median(L[L[:,2]<=m,2]))/2; core=int((np.abs(C[:,2]-mid)<16).sum())
        a1,b1=tie(ca,R); a2,b2=tie(C,R)
        return p,g+' n=%d at=%.1f/%d cg=%.1f/%d cgcore=%d lip=%d maxstep=%.0f'%(n,a1,b1,a2,b2,core,len(L),np.linalg.norm(np.diff(C,axis=0),axis=1).max())
    except Exception as e: return p,g+' ERR '+repr(e)[:100]
if __name__=='__main__':
    ids=[tuple(l.split()) for l in open('zz/abd.txt') if l.strip()]
    with ProcessPoolExecutor(4) as ex:
        for p,s in ex.map(one,ids): print('RR',p[-4:],s,flush=True)
