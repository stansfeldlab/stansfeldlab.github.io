import sys,urllib.request,gzip,collections,time
sys.path.insert(0,'.github/memprotmd'); import update as U
from residues import fetch, FOLDER
for p in sys.argv[1:]:
    pid='pdb_0000'+p; f=FOLDER(pid) if callable(FOLDER) else FOLDER; print('RR',p,U.DATA,f)
    for n in ('web_vis.pdb','at.pdb'):
        t=time.time()
        try: b=fetch(U.DATA+'simulations/%s_default_dppc/files/structures/%s'%(f,n))
        except Exception as e: print('RR',p,n,repr(e)[:150]); continue
        if not b: print('RR',p,n,'none'); continue
        k=len(b); b=gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b; L=b.decode('utf-8','replace').splitlines(); c=collections.Counter(l[17:21].strip() for l in L if l[:4]=='ATOM')
        print('RR',p,n,k,len(b),'%.1fs'%(time.time()-t),c.most_common(26)[:4],{x:c[x] for x in c if x in('DPPC','DPP','POPC','SOL','W','CL','NA+')})
        seen=set()
        for l in L:
            if l[17:21].strip() in('DPPC','DPP','DPC','DPPX') and l[21:27] not in seen and len(seen)<1: seen.add(l[21:27]); i=L.index(l); print('\n'.join('RR   '+x for x in L[i:i+5])); print('RR atoms',[x[12:16].strip() for x in L[i:i+60]])
        print('RR  first',L[0][:80],'|',next(x for x in L if x[:4]=='ATOM'))
