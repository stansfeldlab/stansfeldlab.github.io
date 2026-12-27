import urllib.request,re,collections,time,json
from concurrent.futures import ThreadPoolExecutor
B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/'
def get(u):
    for w in(1,4,9):
        try: return urllib.request.urlopen(u,timeout=60).read().decode()
        except urllib.error.HTTPError as e:
            if e.code<500: return 'HTTP %d %s'%(e.code,e.read()[:200])
        except Exception as e: last=str(e)
        time.sleep(w)
    return 'ERR '+last
print('RR list',get(B+'?list-type=2&max-keys=3')[:600])
for p in('pdb/pdb_00009zez/','pdb/pdb_00007in1/'): print('RR sub',get(B+'?list-type=2&prefix='+p+'&max-keys=5')[:300])
for p in('pdb_00007in1','pdb_000010ac'):
    m=json.loads(get(B+'pdb/'+p+'/metadata.json')); print('RR meta',p,json.dumps(m)[:900]); 
    print('RR ds',get(B+'pdb/'+p+'/ccd2md/dppc/metadata.json')[:1800].replace('\n',' '))
