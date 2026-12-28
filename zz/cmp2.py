import sys,os,gzip,urllib.request,urllib.error,re; sys.path.insert(0,'zz')
import numpy as np, sidecheck as S
from concurrent.futures import ProcessPoolExecutor
B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000%s/ccd2md/%s/%s'
def get(i,d,f):
    for _ in range(3):
        try:
            r=urllib.request.urlopen(B%(i,d,f),timeout=60); b=r.read(); return (gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode('utf-8','replace'),r.headers.get('Last-Modified','')
        except urllib.error.HTTPError as e:
            if e.code in(403,404): return None,''
        except Exception: pass
    return None,'neterr'
def rd(t):
    x=[];P=[]
    for l in t.splitlines():
        if l[:4] not in('ATOM','HETA'): continue
        if l[17:20] in S.AA:
            if l[12:16].strip() in('CA','BB'): x.append((float(l[30:38]),float(l[38:46]),float(l[46:54])))
        elif l[12:16].strip()[:1]=='P': P.append((float(l[30:38]),float(l[38:46]),float(l[46:54])))
    x=np.array(x);P=np.array(P)
    # membrane normal: the direction along which the phosphates fall in two sheets; try z then a grid, refine by the sheets' planes
    best=None
    g=[np.array([0,0,1.])]
    for a in np.arange(0,np.pi,np.pi/18):
        for b in np.arange(np.pi/18,np.pi/2+.01,np.pi/18): g.append(np.array([np.sin(b)*np.cos(a*2),np.sin(b)*np.sin(a*2),np.cos(b)]))
    for u in g:
        h=np.sort(P@u); c=(h[len(h)//20]+h[-len(h)//20])/2; w=np.where(P@u>c); lo=np.where(P@u<=c)
        s=(P[w]@u).std()+(P[lo]@u).std()
        if best is None or s<best[0]: best=(s,u)
    u=best[1]
    for _ in range(8):
        h=P@u; c=np.median(h) if abs(np.mean(h>np.median(h))-.5)<.01 else h.mean(); c=(np.median(h[h>c])+np.median(h[h<=c]))/2
        A=P[h>c]-P[h>c].mean(0); D=P[h<=c]-P[h<=c].mean(0); n=np.linalg.svd(np.r_[A,D],full_matrices=False)[2][2]; n*=np.sign(n@u); u=n
    h=P@u; c=(np.median(h[h>h.mean()])+np.median(h[h<=h.mean()]))/2; th=np.median(h[h>c])-np.median(h[h<=c])
    return x,u,c,th,h[h>c].std()+h[h<=c].std()
def one(a):
    i,m=a
    try:
        t,d=get(i,'physiological','web.pdb')
        if t is None: return i,m,'NOPHYS '+d
        q,_=get(i,'dppc','web.pdb'); x,u,c,th,sd=rd(t); z=x@u-c; cr=0;side=0
        for v in z:
            k=1 if v>8 else -1 if v<-8 else 0
            if k and side and k!=side: cr+=1
            if k: side=k
        s='n=%d date=%s th=%.0f sd=%.1f cross=%d in=%d'%(len(x),re.sub(r'^\w+, (\d+) (\w+) \d+ .*',r'\1\2',d),th,sd,cr,(abs(z)<15).sum())
        if q:
            y,v,e,t2,s2=rd(q)
            if len(y)==len(x):
                # same frame? superpose the proteins, turn the DPPC normal with them
                A=y-y.mean(0);C=x-x.mean(0);U,_,V=np.linalg.svd(A.T@C);R=U@np.diag([1,1,np.sign(np.linalg.det(U@V))])@V; r=np.sqrt(((A@R-C)**2).sum(1).mean()); w=v@R
                sg=np.sign(w@u) or 1; zd=(y@v-e)*sg; k=(abs(z)<15)|(abs(zd)<15)
                s+=' tilt=%.0f shift=%.1f rms=%.1f dcross_in=%d'%(np.degrees(np.arccos(min(1,abs(w@u)))),np.median((z-zd)[k]) if k.any() else 99,r,(abs(zd)<15).sum())
            else: s+=' LEN %d'%len(y)
        else: s+=' NODPPC'
        return i,m,s
    except Exception as e: return i,m,'ERR '+repr(e)[:90]
if __name__=='__main__':
    L=[l.split() for l in open('zz/phall.txt')][int(os.environ.get('K',0))::5]
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(one,L,chunksize=2): print('RR',*r,flush=True)
