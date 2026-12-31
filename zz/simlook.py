import sys,urllib.request,gzip,collections,time,json
B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000%s/memprotmd/dppc/'
def get(u):
    b=urllib.request.urlopen(u,timeout=120).read(); return len(b),(gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode('utf-8','replace')
for p in sys.argv[1:]:
    try: k,m=get(B%p+'metadata.json'); m=json.loads(m); print('RR',p,list(m)[:20],[ (f.get('path'),f.get('size')) for f in m.get('files',[]) if 'structures' in str(f.get('path'))][:12])
    except Exception as e: print('RR',p,'meta',repr(e)[:120])
    for n in ('structures/web_vis.pdb','structures/at.pdb','files/structures/web_vis.pdb','files/structures/at.pdb'):
        t=time.time()
        try: k,b=get(B%p+n)
        except Exception as e: print('RR',p,n,repr(e)[:60]); continue
        L=b.splitlines(); c=collections.Counter(l[17:21].strip() for l in L if l[:4]=='ATOM')
        print('RR',p,n,k,len(b),'%.1fs'%(time.time()-t),{x:v for x,v in c.items() if v and x not in 'ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL HSD HSE'.split()})
        i=next((i for i,l in enumerate(L) if l[17:21].strip().startswith('DP')),None)
        if i is not None: print('RR   lip',L[i],'|',sorted({x[12:16].strip() for x in L[i:i+130] if x[21:27]==L[i][21:27]})[:60])
        print('RR   first',next(x for x in L if x[:4]=='ATOM'))
