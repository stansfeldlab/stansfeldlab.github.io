import json,sys,subprocess
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
for p in ['pdb_00001k4c','pdb_00002omf','pdb_00007onl','pdb_000022wn','pdb_000023ii','pdb_00005era','pdb_00001j4n']:
    try:
        sim=p not in pend
        if sim: t=S.get(S.BUCKET+p+'/'+M.SIM); lips=['DPPC']
        else:
            m=json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json'))
            t=S.get(S.BUCKET+p+'/'+S.BUILT+'/'+m['viewer']['path']); lips=m['viewer'].get('lipids') or ['DPPC']
        txt=t.decode('utf-8','replace'); open('/tmp/sys.pdb','w').write(txt)
        js=subprocess.run(['node','zz/cls.mjs','/tmp/sys.pdb',json.dumps(lips)],capture_output=True,text=True)
        prot,named,lip,h,up,tags=M.read(txt)
        mid,half=list(M.bilayers(h,up,False))[0]
        pxyz,pel=C.atoms(prot,mid)
        who=np.array([i for i,_,_,_ in lip]); lxyz=np.array([x for _,_,_,x in lip],float); lxyz[:,2]-=mid
        nl=who.max()+1; tp=cKDTree(pxyz); tl=cKDTree(lxyz)
        touch=np.zeros(nl,bool)
        np.logical_or.at(touch,who,tp.query_ball_point(lxyz,4.0,return_length=True)>0)
        pairs=np.array(list(tl.query_pairs(4.0)),int)
        a,b=who[pairs[:,0]],who[pairs[:,1]]; k=a!=b; a,b=a[k],b[k]
        free=~touch; shell=np.zeros(nl,bool)
        shell[a[free[b]]]=True; shell[b[free[a]]]=True
        n=[int(free.sum()),int((touch&shell).sum()),int((touch&~shell).sum())]
        print('RR Q|%s|python %s|node %s'%(p,n,(js.stdout or js.stderr).strip()[:120]),flush=True)
    except Exception as e: print('RR N|',p,repr(e)[:90],flush=True)
