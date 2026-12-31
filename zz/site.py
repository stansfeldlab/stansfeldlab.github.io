import sys,json,time; sys.path.insert(0,'.github/memprotmd'); import snapshot as S
from concurrent.futures import ProcessPoolExecutor
def go(p):
    pid='pdb_0000'+p; t=time.time(); r=S.work((pid,None,'/tmp/%s.json'%p,S.path_rules('memprotmd',pid),time.time()+9e9))
    if r[1] is None: return 'RR %s NOT %s'%(p,r[2])
    d=json.load(open('/tmp/%s.json'%p)); w=d.get('pore') or {}
    return 'RR %s %.0fs begins %s pore %s %s | '%(p,time.time()-t,d.get('begins'),w.get('min'),'closed' if w.get('closed') else '')+' || '.join('; '.join('%s x%d r%.1f/%.1f core%.2f ring%.2f lip%d'%(x['is'],x['n'],x['r'],x['min'],x['core'],x['ring'],x['lipids']) for x in m) for m in d.get('lumens',[]))
with ProcessPoolExecutor(4) as ex:
    for o in ex.map(go,sys.argv[1:]): print(o,flush=True)
for p in ('9vks','28mc','9g49','35vc'):
    d=open('/tmp/%s.json'%p).read(); import gzip,base64; b=base64.b64encode(gzip.compress(d.encode())).decode()
    for k in range(0,len(b),20000): print('RR J|%s|%d|%s'%(p,k//20000,b[k:k+20000]))
