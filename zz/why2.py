import json,sys,numpy as np
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S
for p in open('zz/ids.txt').read().strip().split(','):
    t=S.get(S.BUCKET+p+'/'+M.SIM).decode()
    prot,named,*_=M.read(t); ca=np.array([dict(a)['CA'] for _,a in prot if 'CA' in dict(a)]); n=''.join(S.ONE[r] for r,a in prot if 'CA' in dict(a))
    d=np.linalg.norm(np.diff(ca,axis=0),axis=1)
    rn=[]; last=None
    for l in t.splitlines():
        if l[:4]=='ATOM' and l[12:16].strip()=='CA': rn.append(l[22:27].strip())
    print('RR U|%s|%d|gaps %s|%s|%s'%(p[-4:],len(n),[(int(i)+1,round(float(d[i]),1)) for i in np.flatnonzero(d>4.2)],''.join(n[-760:]),rn[-160:-150]))
