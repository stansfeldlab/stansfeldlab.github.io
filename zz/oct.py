import glob,gzip,numpy as np
def ca(p):
    b=open(p,'rb').read(); t=(gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode(); ch=[];last=None;n=0
    for l in t.splitlines():
        if l[:4]=='ATOM' and l[12:16].strip()=='CA':
            r=int(l[22:26]); x=[float(l[30+8*k:38+8*k]) for k in range(3)]
            if last is None or l[21]!=last[0] or r<last[1] or l[:3]=='TER': ch.append([])
            ch[-1].append((l[17:20],r,x)); last=(l[21],r)
    return ch
def fit(A,B):
    a,b=A.mean(0),B.mean(0); u,s,v=np.linalg.svd((A-a).T@(B-b)); d=np.sign(np.linalg.det(u@v)); r=u@np.diag([1,1,d])@v; return np.sqrt((((A-a)@r-(B-b))**2).sum(1).mean())
T={}
for i in('3m9i','8sjx','1sor','8sjy'):
    if not glob.glob(f'sys/**/pdb_0000{i}/ccd2md/dppc/structure.pdb',recursive=True): continue
    c=ca(glob.glob(f'sys/**/pdb_0000{i}/ccd2md/dppc/structure.pdb',recursive=True)[0]); X=[np.array([x for _,_,x in q]) for q in c]
    cen=np.mean([x.mean(0) for x in X],0); print('RR',i,'chains',[len(x) for x in X],'radius',[round(float(np.hypot(*(x.mean(0)-cen)[:2])),1) for x in X])
    up=[k for k in range(len(X)) if X[k].mean(0)[2]>cen[2]]; k=up[0]
    d=[(round(float(np.linalg.norm(X[j].mean(0)-X[k].mean(0))),1),int((np.linalg.norm(X[k][:,None]-X[j][None],axis=2)<8).sum())) for j in up[1:]]; print('RR',i,'same side: (distance, CA pairs under 8 A)',d)
    cc=[(j,int((np.linalg.norm(X[k][:,None]-X[j][None],axis=2)<8).sum())) for j in range(len(X)) if j not in up]; print('RR',i,'other side pairs',cc)
