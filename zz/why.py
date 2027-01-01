import sys,json,collections
sys.path.insert(0,'.github/memprotmd')
import snapshot as S
for p,k in (('pdb_000021sb',None),('pdb_00001k4c','sim')):
    if k: t=S.get(S.BUCKET+p+'/memprotmd/dppc/structures/web_vis.pdb')
    else:
        m=json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json')); t=S.get(S.BUCKET+p+'/'+S.BUILT+'/'+m['viewer']['path'])
    L=t.decode().splitlines(); c=collections.Counter(l[17:21] for l in L if l[:6] in('ATOM  ','HETATM')); print('RR L|',p,c.most_common(8)[-4:],[l for l in L if 'DP' in l[17:21]][:2])
