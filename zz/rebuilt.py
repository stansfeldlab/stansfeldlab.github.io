import sys,os,glob,json,gzip,csv,io,re
import numpy as np
sys.path.insert(0,'.github/memprotmd'); sys.path.insert(0,'zz'); import snapshot as S
from ref import opm
from scipy.spatial import cKDTree
print('RR files',[f for f in glob.glob('art/**/*',recursive=True) if '5c78' in f and '/dppc/' in f][:40])
def rd(f):
    b=open(f,'rb').read(); return (gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode()
def meas(web,amap,p):
    prot,lip=S.read_system(web); mid,th,up=S.bilayer(lip); P=np.array([x for _,_,n,x in lip if n=='P']); iu=np.array([u for (_,_,n,_),u in zip(lip,up) if n=='P']); U,L=P[iu],P[~iu]
    ca=np.array([dict(a).get('CA',(np.nan,)*3) for _,a in prot]); am=list(csv.DictReader(io.StringIO(amap),delimiter='\t')); key=[(m['auth_asym_id'],m['auth_seq_id']+(m['pdbx_PDB_ins_code'] or '').strip('?. ')) for m in am]
    O=opm(p); k=[]; seen=set()
    for q,c in zip(key,ca):
        if q in seen or q not in O or not np.isfinite(c[0]) or not np.isfinite(O[q]): continue
        seen.add(q); h=(U[cKDTree(U[:,:2]).query(c[:2],k=6)[1]][:,2].mean()+L[cKDTree(L[:,:2]).query(c[:2],k=6)[1]][:,2].mean())/2; k.append((O[q],c[2]-h,c[2]-mid))
    x,y,g=np.array(k).T; s=np.sign(np.corrcoef(x,g)[0,1]); c=np.abs(x)<20
    return dict(spread=round(float((U[:,2].std()+L[:,2].std())/2),1),thick=round(th,1),opm_flat=round(float(np.median(abs(x-s*g)[c])),1),opm_local=round(float(np.median(abs(x-s*y)[c])),1))
for i in('5c78','4b7o','5t3r','1y5n'):
    p='pdb_0000'+i; b=S.BUCKET+p+'/'+S.BUILT+'/'
    try: print('RR',i,'published',meas(S.get(b+'web.pdb').decode(),S.get(b+'build/author-map.tsv').decode(),p))
    except Exception as e: print('RR',i,'published err',e)
    w=[f for f in glob.glob('art/**/web.pdb*',recursive=True) if i in f and 'ccd2md/dppc' in f]; a=[f for f in glob.glob('art/**/author-map.tsv',recursive=True) if i in f and 'ccd2md/dppc' in f]; e=[f for f in glob.glob('art/**/posecheck.json',recursive=True) if i in f and 'ccd2md/dppc' in f]
    try: print('RR',i,'rebuilt  ',meas(rd(w[0]),rd(a[0]),p),rd(e[0])[:420].replace('\n','') if e else '')
    except Exception as x: print('RR',i,'rebuilt err',x,w,a)
