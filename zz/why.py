import json,sys
import numpy as np
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
for p in ['pdb_00005era','pdb_00001k4c','pdb_00007onl']:
    d=json.load(open('memprotmd/data/lumens/%s.json'%p))
    P=d.get('pore') or {}
    way=np.array([x[:4] for x in P.get('way') or []],float)
    sim=p not in pend
    if sim: t=S.get(S.BUCKET+p+'/'+M.SIM)
    else:
        m=json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json')); t=S.get(S.BUCKET+p+'/'+S.BUILT+'/'+m['viewer']['path'])
    prot,named,lip,h,up,_=M.read(t.decode('utf-8','replace'))
    bl=list(M.bilayers(h,up,False))
    mid,half=bl[0]
    xyz,el=C.atoms(prot,mid)
    print('RR Q|',p,'sim',sim,'waypts',len(way),'bilayers',len(bl),'mid %.1f half %.1f'%(mid,half),
          'atoms',len(xyz),'z-range atoms %.1f..%.1f'%(xyz[:,2].min(),xyz[:,2].max()),
          'way z raw %.1f..%.1f'%(way[:,2].min(),way[:,2].max()),
          'radii %.1f..%.1f'%(way[:,3].min(),way[:,3].max()),flush=True)
