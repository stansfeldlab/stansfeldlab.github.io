import sidecheck as S,numpy as np
def rdp(p):
    k=[];h=[]
    for l in open(p):
        if l[:4] in('ATOM','HETA') and l[17:20] not in S.AA and l[17:20] not in('SOL','TIP','HOH') and l[12:16].strip()[:1]=='P': (k if l[17:20]=='KLA' else h).append([float(l[30:38]),float(l[38:46]),float(l[46:54])])
    s,x=S.ca(p); return s,x,np.array(k),np.array(h)
