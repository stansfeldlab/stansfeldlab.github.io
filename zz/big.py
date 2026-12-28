import json,glob,csv,urllib.request,gzip,io,collections
from concurrent.futures import ThreadPoolExecutor
AA=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS HSD HSE HSP HID HIE HIP ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL CYM CYX ASH GLH LYN LSN MSE'.split())
B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/'
def get(u):
    r=urllib.request.urlopen(u,timeout=300); b=r.read(); return (gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode('utf-8','replace')
idx=json.load(open('memprotmd/data/index.json')); short=set(idx['shortFiles'].split()); pend=set(idx['pending'])
c=[]
for f in glob.glob('memprotmd/data/entries/*.json'):
    d=json.load(open(f)); k=f.split('/')[-1][:-5]
    n=((d.get('sim') or {}).get('sim_validate') or {}).get('n_protein_residues') or 0
    if k not in pend and (n>4000 or n==0): c.append((k,n,1))
print('RR candidates',len(c),c[:2])
def look(x):
    k,n,fs=x
    for u in [B+'pdb/'+k+'/memprotmd/dppc/structures/web_vis.pdb']:
        try: t=get(u)
        except Exception as e: return k,n,'ERR '+str(e)[:40]
        at=None;m=0;nums=[];hs=0
        for l in t.split('\n'):
            if l[:5] in('HELIX','SHEET'): hs+=1
            if l[:4]=='ATOM' and l[17:20] in AA:
                q=l[17:27]
                if q!=at: at=q;m+=1;nums.append(l[21:26])
        return k,n,m,hs,nums[:1],nums[9995:10003] or nums[-1:],t.count('\nATOM')

with ThreadPoolExecutor(12) as p: r=list(p.map(look,c))
err=[x for x in r if isinstance(x[2],str)]; ok=[x for x in r if not isinstance(x[2],str)]
print('RR errors',len(err),err[:3])
big=[x for x in ok if x[2]>9999]
print('RR big',len(big))
for x in big: print('RR',x)
print('RR near',sorted([(x[2],x[0]) for x in ok if x[2]<=9999])[-5:])
print('RR 8ec0',[x for x in ok if x[0].endswith('8ec0')])
