import sys; sys.path.insert(0,'zz')
from kinall import g
import sidecheck as S, kincheck as K, numpy as np, os
for i in '1bh3 1prn 3por 2por 2y0h 3t0s 2y0l 3t20 9fw9 9fwb 4d5d 4d51 9i93 9i94 8us2'.split():
    _,s=g(i); t=open('w/%s.pdb'%i).read(); seq,x=S.ca('w/%s.pdb'%i)
    k=[];h=[]
    for l in t.splitlines():
        if l[:4] in('ATOM','HETA') and l[17:20] not in S.AA:
            if l[17:20]=='KLA': k.append((l[12:16].strip(),float(l[46:54])))
            elif l[12:16].strip()[:1]=='P': h.append(float(l[46:54]))
    kp=[z for a,z in k if a[:1]=='P'] or [z for a,z in k]; c=(np.median(kp)+np.median(h))/2
    z=(x[:,2]-c)*s; print('RR',i,s,'KLA P at %.0f, PL P at %.0f'%((np.median(kp)-c)*s,(np.median(h)-c)*s),'z pct',np.percentile(z,[0,5,25,50,75,95,100]).round().tolist(),'Nterm %.0f Cterm %.0f'%(z[0],z[-1]),'first seg',seq[:12]); 
    for q in range(0,min(len(z),300),100): print('RR   ',' '.join('%d'%v for v in z[q:q+100]))
