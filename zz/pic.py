import sys,os,io,base64,re,numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
i=sys.argv[1]; fs=[f for f in sys.argv[2:] if f and os.path.exists(f)]
AA=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL HIH HID'.split())
fig,ax=plt.subplots(len(fs),2,figsize=(12,6.4*len(fs)),squeeze=False)
for row,f in enumerate(fs):
    if f.endswith('.gro'):
        L=open(f).read().split('\n'); n=int(L[1]); r=np.array([l[5:10].strip() for l in L[2:2+n]]); a=np.array([l[10:15].strip() for l in L[2:2+n]]); X=np.array([[float(l[20:28]),float(l[28:36]),float(l[36:44])] for l in L[2:2+n]]); box=np.array([float(v) for v in L[2+n].split()[:3]])
    else:
        L=[l for l in open(f) if l[:4] in('ATOM','HETA')]; r=np.array([l[17:20].strip() for l in L]); a=np.array([l[12:16].strip() for l in L]); X=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in L])/10; box=np.ptp(X,axis=0)
    pr=np.isin(r,list(AA)); po=a=='PO4'; w=r=='W'; du=r=='DUM'; c=X[pr].mean(0); Y=X-c
    if po.any():
        z=np.sort(X[po][:,2]); g=[0]+[k+1 for k in range(len(z)-1) if z[k+1]-z[k]>0.8]+[len(z)]; print('RR',i,os.path.basename(f),'box',box.round(1),'beads',len(r),'protein beads',int(pr.sum()),'PO4 layers (nm from the protein centre: count):',' '.join('%.1f:%d'%(z[p:q].mean()-c[2],q-p) for p,q in zip(g,g[1:])))
        q=np.sort([z[p:q].mean() for p,q in zip(g,g[1:])])
    for k,(p,q) in enumerate(((0,1),(1,0))):
        s=np.abs(Y[:,q])<1.2; A=ax[row][k]
        for m,col,sz in ((w,'#cfe3f5',.6),(du,'#888888',1),(po,'#1f4fa8',7),(pr,'#e08a1e',1.5)): A.scatter(Y[m&s,p],Y[m&s,2],s=sz,c=col,lw=0)
        A.set_aspect('equal'); A.set_title('%s %s'%(i.upper(),os.path.basename(f)),fontsize=9); A.set_xlabel('xy'[p]+' (nm)'); A.set_ylabel('z (nm)')
plt.tight_layout(); b=io.BytesIO(); plt.savefig(b,format='jpeg',dpi=60); s=base64.b64encode(b.getvalue()).decode(); print()
for q in range(0,len(s),8000): print('D|%s|%d|%s'%(i,q//8000,s[q:q+8000]))
