import sys,gzip,csv,json,itertools,tempfile,os,urllib.request; sys.path.insert(0,'zz')
import kincheck as K, sidecheck as S
from concurrent.futures import ProcessPoolExecutor,ThreadPoolExecutor
os.makedirs('w',exist_ok=True)
ids=open('zz/gno.txt').read().split()
def g(i):
    try:
        d=urllib.request.urlopen(K.BUCKET%i,timeout=60).read()
        t=(gzip.decompress(d) if d[:2]==b'\x1f\x8b' else d).decode('utf-8','replace'); s=K.lps_side(t)
        if s is None: return i,None
        open('w/%s.pdb'%i,'w').write(t); return i,s
    except Exception as e: return i,None
def pair(a):
    i,j=a; nz,m=K.chain_normal('w/%s.pdb'%i,'w/%s.pdb'%j); n=min(len(S.ca('w/%s.pdb'%i)[0]),len(S.ca('w/%s.pdb'%j)[0]))
    return i,j,nz,m,n
if __name__=='__main__':
    with ThreadPoolExecutor(16) as ex: side={i:s for i,s in ex.map(g,ids) if s}
    print('RR0',len(side))
    U={r['pdb_id'][8:]:set(r['uniprot'].split('; '))-{''} for r in csv.DictReader(open('zz/entries.tsv'),delimiter='\t')}
    P=[(i,j) for i,j in itertools.combinations(sorted(side),2) if U.get(i,set())&U.get(j,set())]
    print('RR0 pairs',len(P))
    with ProcessPoolExecutor(4) as ex:
        for i,j,nz,m,n in ex.map(pair,P,chunksize=8): print('RR',i,j,side[i],side[j],'None' if nz is None else '%.2f'%nz,m,n,flush=True)
