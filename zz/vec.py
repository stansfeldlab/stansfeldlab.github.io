import sys,os; sys.path.insert(0,'zz')
from kinall import g
import sidecheck as S,kincheck as K,numpy as np,difflib
def rd(i):
    g(i); t=open('w/%s.pdb'%i).read(); k=[];h=[]
    for l in t.splitlines():
        if l[:4] in('ATOM','HETA') and l[17:20] not in S.AA and l[12:16].strip()[:1]=='P': (k if l[17:20]=='KLA' else h).append([float(l[30:38]),float(l[38:46]),float(l[46:54])])
    s,x=S.ca('w/%s.pdb'%i); k=np.array(k);h=np.array(h); 
    # normal: smallest axis of one leaflet, pointing to the LPS
    u=np.linalg.svd(k-k.mean(0),full_matrices=False)[2][2]; d=(k.mean(0)-h.mean(0))@u; u=u*np.sign(d); return s,x,u,abs(d),(k.mean(0)+h.mean(0))/2
for i,kin in (('1bh3','1prn 2prn 8prn'),('6i97','6i96 6i98 6z8a'),('9co2','4c4v 6qgw'),('4d5d','4d51 4v3g'),('9i93','9i94 4q35'),('2ynk','2ynk'),('8us2','8us2'),('9fw9','9fwb')):
    s,x,u,d,c=rd(i); z=(x-c)@u; print('RR',i,'normal',u.round(2).tolist(),'gap %.0f'%d,'end %.0f start %.0f bulk %d/%d'%(z[-1],z[0],(z>20).sum(),(z<-20).sum()),flush=True)
    for j in kin.split():
        try: sj,xj,uj,dj,_=rd(j)
        except Exception as e: print('RR',j,repr(e)[:60]); continue
        for m in sorted(difflib.SequenceMatcher(None,sj,s,autojunk=False).get_matching_blocks(),key=lambda m:-m.size)[:2]:
            n=min(m.size,120)
            if n<40: continue
            p=xj[m.a:m.a+n];q=x[m.b:m.b+n]; a=p-p.mean(0);b=q-q.mean(0); U,_,V=np.linalg.svd(a.T@b); R=U@np.diag([1,1,np.sign(np.linalg.det(U@V))])@V
            print('RR   ',j,'cos %.2f rmsd %.1f n %d'%((uj@R)@u,np.sqrt(((a@R-b)**2).sum(1).mean()),n),flush=True)
