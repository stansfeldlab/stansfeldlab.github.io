import json,gzip,sys
import numpy as np
sys.path.insert(0,'.github/memprotmd'); import snapshot as S
B='art/out/pdb/pdb_00005c78/ccd2md/dppc/'; print('RR',open(B+'build/posecheck.json').read().replace('\n','')[:700])
t=open(B+'web.pdb','rb').read(); t=(gzip.decompress(t) if t[:2]==b'\x1f\x8b' else t).decode(); p,l=S.read_system(t); z=np.array([x[2] for _,_,n,x in l if n=='P']); ca=np.array([dict(a)['CA'][2] for _,a in p if 'CA' in dict(a)]); print('RR P z hist',np.histogram(z,bins=12)[0].tolist(),np.histogram(z,bins=12)[1].round().tolist(),'CA z',ca.min(),ca.max())
