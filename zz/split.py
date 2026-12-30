"""TOC-TIC: orient the barrel chains and the helical chains each on their own; angle and distance between the two membranes."""
import sys,subprocess,re,os; sys.path.insert(0,'tools/memprotmd-systems')
import numpy as np, posecheck
src=sys.argv[1]; L=[l for l in open(src) if l[:4]=='ATOM']; ch={}
for l in L: ch.setdefault(l[21],[]).append(l)
def bb(c): 
    q=[l for l in ch[c] if l[12:16].strip()=='BB']; return np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in q]),[l[17:20] for l in q]
B,H=[],[]
for c in ch:
    X,n=bb(c)
    if len(X)<20: continue
    d2=np.linalg.norm(X[2:]-X[:-2],axis=1); s=0; run=0
    for v in list((d2>5.8)&(d2<7.6))+[False]:
        if v: run+=1
        else: s+=run>=8; run=0
    h=len(posecheck.helix_axes(X,n)); print('RR chain',c,len(X),'long strands',s,'hydrophobic helices',h)
    if s>=10 and h==0: B.append(c)
    elif h>=1: H.append(c)
print('RR barrel chains',B,'helical chains',H)
def fit(cs,name,mt):
    open(name+'.pdb','w').writelines(l for c in cs for l in ch[c]); subprocess.run(['mempro','-f',name+'.pdb','-mt',mt,'-side','off','-o',name],stdout=open(name+'.log','w'),stderr=subprocess.STDOUT)
    e=re.search(r'Potential Energy \(rel\): (\S+)',open(name+'/Rank_1/info_rank_1.txt').read()).group(1)
    P=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in open(name+'/Rank_1/oriented_rank_1.pdb') if l[:4]=='ATOM' and l[17:20]!='DUM']); Q=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for c in cs for l in ch[c]])[:len(P)]
    p0,q0=P.mean(0),Q.mean(0); u,_,vt=np.linalg.svd((P-p0).T@(Q-q0)); R=(u@np.diag([1,1,np.sign(np.linalg.det(u@vt))])@vt).T; rms=np.sqrt((((P-p0)@R.T+q0-Q)**2).sum(1).mean())
    n=R@np.array([0,0,1.]); o=R@(np.zeros(3)-p0)+q0; print('RR',name,'energy',e,'fit rmsd %.2f'%rms,'tilt from z %.0f'%np.degrees(np.arccos(abs(n[2])))); return n,o,Q
nb,ob,Qb=fit(B,'barrels','24'); nh,oh,Qh=fit(H,'helical','28')
print('RR angle between the membranes %.0f deg'%np.degrees(np.arccos(min(1,abs(nb@nh)))))
c=Qb.mean(0); c=c-((c-ob)@nb)*nb   # the outer membrane at the barrels
print('RR height of the outer membrane at the barrels above the inner membrane plane %.0f A'%abs((c-oh)@nh))
