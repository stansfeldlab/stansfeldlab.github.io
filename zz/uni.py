import json,urllib.request,time,base64,zlib
r=json.load(open('zz/rcsb.json')); A=sorted({a for v in r.values() for a in v['um']}); print('RR0',len(A))
out={}
def f(u):
    for t in range(5):
        try: return json.loads(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'MemProtMD (stansfeldlab.github.io)'}),timeout=90).read())
        except Exception as e: err=e; time.sleep(4*(t+1))
    print('RR0 fail',repr(err)[:100]); return {}
for i in range(0,len(A),100):
    d=f('https://rest.uniprot.org/uniprotkb/accessions?fields=accession,cc_subcellular_location,cc_similarity,keyword&format=json&accessions='+','.join(A[i:i+100]))
    for e in d.get('results',[]):
        L=sorted({s['location']['value']+('|'+s['topology']['value'] if 'topology' in s else '') for c in e.get('comments',[]) if c.get('commentType')=='SUBCELLULAR LOCATION' for s in c.get('subcellularLocations',[])})
        S=[t['value'] for c in e.get('comments',[]) if c.get('commentType')=='SIMILARITY' for t in c.get('texts',[])]
        out[e['primaryAccession']]=[L,[k['id'] for k in e.get('keywords',[])],S,e.get('entryType','')[:12],{k['id']:k['name'] for k in e.get('keywords',[])}]
        for s in e.get('secondaryAccessions',[]): 
            if s in A: out[s]=out[e['primaryAccession']]
    time.sleep(.3)
print('RR0 got',len(out)); names={}
for v in out.values(): names.update(v.pop())
b=base64.b64encode(zlib.compress(json.dumps([out,names]).encode(),9)).decode(); print()
for j in range(0,len(b),8000): print('U|%d|%s'%(j//8000,b[j:j+8000]))
