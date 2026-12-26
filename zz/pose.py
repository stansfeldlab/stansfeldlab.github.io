import sys,subprocess,os,re,csv,io,json
import numpy as np
sys.path.insert(0,'.github/memprotmd'); import snapshot as S
from ref import opm
i=sys.argv[1]; p='pdb_0000'+i; b=S.BUCKET+p+'/'
open('built.pdb','wb').write(S.get(b+'mempro/oriented.pdb')); info=S.get(b+'mempro/info_rank_1.txt').decode()
am=list(csv.DictReader(io.StringIO(S.get(b+S.BUILT+'/build/author-map.tsv').decode()),delimiter='\t')); key=[(m['auth_asym_id'],m['auth_seq_id']+(m['pdbx_PDB_ins_code'] or '').strip('?. ')) for m in am]
L=[l for l in open('built.pdb') if l.startswith('ATOM') and 'DUM' not in l]; open('cg.pdb','w').writelines(L)
bb=lambda f:[float(l[46:54]) for l in open(f) if l.startswith('ATOM') and l[12:16].strip()=='BB' and 'DUM' not in l]
en=lambda t:float(re.search(r'Potential Energy \(rel\): (\S+)',t)[1]); O=opm(p)
def d(z):
    if len(z)!=len(key): return 'length %d %d'%(len(z),len(key))
    k=[(O[q],v) for q,v in dict(zip(key[::-1],z[::-1])).items() if q in O and np.isfinite(O[q])]; x,y=np.array(k).T; y=y*np.sign(np.corrcoef(x,y)[0,1]); return round(float(np.median(np.abs(x-y)[np.abs(x)<20])),1)
r=dict(id=i,published=d(bb('built.pdb')),e_pub=en(info))
mt=re.search(r'Membrane Thickness: (\S+)',info); a=['-mt',str(int(float(mt[1])))] if mt and float(mt[1])<34 else []
subprocess.run(['mempro','-f','cg.pdb','-o','full',*a],capture_output=True,text=True)
f='full/Rank_1/'
if os.path.exists(f+'info_rank_1.txt'): r.update(full=d(bb(f+'oriented_rank_1.pdb')),e_full=en(open(f+'info_rank_1.txt').read()),mt=a)
print('RR',json.dumps(r))
