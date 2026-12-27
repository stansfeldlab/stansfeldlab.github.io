import sys,json; sys.path.insert(0,'zz')
from cg import *
three=dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),'ARNDCQEGHILKMFPSTWYV'))
for p in sys.argv[1:]:
    p='pdb_0000'+p; D='memprotmd/dppc/structures/'
    t=get(B%p+D+'web_vis.pdb'); r=get(B%p+'input/%s-ready.pdb'%p); c=get(B%p+D+'cg.pdb')
    ca=read(t)[0]; R=read(r)[0]; C,L=cg(c)
    P=np.array([[float(x[30:38]),float(x[38:46]),float(x[46:54])] for x in t.splitlines() if x[:4]=='ATOM' and x[17:20]=='DPP' and x[12:16].strip() in('P','P8')])
    seq=''.join(three.get(x[17:20],'X') for x in r.splitlines() if x[:4]=='ATOM' and x[12:16].strip()=='CA')
    print('RR S',seq)
    for n,X in(('at',ca),('cg',C),('ref',R),('Pat',P),('Pcg',L)):
        print('RR XYZ',n,len(X)); 
        for i in range(0,len(X),60): print('RR X',n,' '.join('%.0f,%.0f,%.0f'%tuple(v) for v in X[i:i+60]))
