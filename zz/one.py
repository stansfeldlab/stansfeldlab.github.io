import sys; sys.path.insert(0,'zz')
from cg import *
import numpy as np
for p in sys.argv[1:]:
    p='pdb_0000'+p; D='memprotmd/dppc/structures/'
    t=get(B%p+D+'web_vis.pdb'); r=get(B%p+'input/%s-ready.pdb'%p); c=get(B%p+D+'cg.pdb')
    ca=read(t)[0]; R=read(r)[0]; C,L=cg(c)
    print('RR',p[-4:],'n',len(ca),len(R),len(C),'at',tie(ca,R) if len(ca)==len(R) else '-','cg',tie(C,R) if len(C)==len(R) else '-')
    for nm,X in(('ref',R),('at',ca),('cg',C)):
        d=np.linalg.norm(np.diff(X,axis=0),axis=1); print('RR',nm,'breaks',[(int(i),round(float(d[i]),1)) for i in np.where(d>(4.6 if nm!='cg' else 7))[0]][:20],'ext',np.ptp(X,axis=0).round())
    z=C[:,2]; print('RR protein z',np.percentile(z,[0,5,25,50,75,95,100]).round()); print('RR PO4',len(L)); 
    if len(L):
        m=np.median(L[:,2]); u=L[L[:,2]>m]; l=L[L[:,2]<=m]; mid=(np.median(u[:,2])+np.median(l[:,2]))/2; print('RR leaflets',len(u),len(l),np.percentile(u[:,2],[0,5,50,95,100]).round(1),np.percentile(l[:,2],[0,5,50,95,100]).round(1),'core',int((abs(z-mid)<16).sum()),'xy lip',np.ptp(L[:,:2],axis=0).round(),'cent',L[:,:2].mean(0).round(),C[:,:2].mean(0).round())
    print('RR lines',[x for x in t.splitlines() if x[:6] in('CRYST1','TITLE ')][:3])
    import collections; print('RR het',collections.Counter(x[17:21] for x in t.splitlines() if x[:4]=='ATOM' and x[17:20] not in AA).most_common(8))
    ch=collections.OrderedDict()
    for x in r.splitlines():
        if x[:4]=='ATOM' and x[12:16].strip()=='CA': ch.setdefault(x[21],[]).append(int(x[22:26]))
    print('RR chains',[(k,len(v),v[0],v[-1]) for k,v in ch.items()])
