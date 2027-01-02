import json,sys,subprocess
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
for p in ['pdb_00001k4c','pdb_00002omf','pdb_000022wn','pdb_000023ii','pdb_00005era']:
    try:
        sim=p not in pend
        if sim:
            t=S.get(S.BUCKET+p+'/'+M.SIM); lips=['DPPC']
        else:
            m=json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json'))
            t=S.get(S.BUCKET+p+'/'+S.BUILT+'/'+m['viewer']['path']); lips=m['viewer'].get('lipids') or ['DPPC']
        txt=t.decode('utf-8','replace')
        open('/tmp/sys.pdb','w').write(txt)
        js=subprocess.run(['node','zz/cls.mjs','/tmp/sys.pdb',json.dumps(lips)],capture_output=True,text=True)
        prot,named,lip,h,up,tags=M.read(txt)
        mid,half=list(M.bilayers(h,up,False))[0]
        pxyz,pel=C.atoms(prot,mid)
        who=np.array([i for i,_,_,_ in lip]); lxyz=np.array([x for _,_,_,x in lip],float); lxyz[:,2]-=mid
        nl=who.max()+1; tp=cKDTree(pxyz); tl=cKDTree(lxyz)
        nb=np.array([len(x) for x in tp.query_ball_point(lxyz,10.0)],float)
        n=[0,0,0]
        for i in range(nl):
            m_=who==i; idxs=np.flatnonzero(m_); k=idxs[np.argmax(nb[m_])]
            b=nb[k]
            lp=sum(1 for j in tl.query_ball_point(lxyz[k],10.0) if who[j]!=i)
            sh=b/max(b+lp,1.0) if b else 0.0
            n[0 if sh<0.20 else 1 if sh<0.65 else 2]+=1
        print('RR Q|%s|python %s|node %s'%(p,n,(js.stdout or js.stderr).strip()[:160]),flush=True)
    except Exception as e: print('RR N|',p,repr(e)[:90],flush=True)
