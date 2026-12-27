import urllib.request,urllib.parse,re,collections,time,gzip
from concurrent.futures import ThreadPoolExecutor
H='https://memprotmd-data.s3.eu-north-1.amazonaws.com/'; B=H+'?list-type=2&max-keys=1000'
def get(u,b=False):
    for w in(1,3,8,20):
        try: d=urllib.request.urlopen(u,timeout=90).read(); return d if b else d.decode()
        except Exception as e: last=e; time.sleep(w)
    raise last
def walk(p):
    out=[]; tok=None
    while True:
        t=get(B+'&prefix='+p+('&continuation-token='+urllib.parse.quote(tok,safe='') if tok else ''))
        for c in re.findall(r'<Contents>(.*?)</Contents>',t,re.S):
            k=re.search('<Key>([^<]+)',c)[1]; q=k.split('/')
            ds='/'.join(q[2:4]) if len(q)>4 and q[2] in('memprotmd','ccd2md') else q[2] if len(q)>3 else 'entry'
            out.append((ds,q[-1] if ds!='entry' else 'x',re.search('ETag>(?:&quot;|")?([0-9a-f-]+)',c)[1],int(re.search('<Size>(\d+)',c)[1]),k))
        m=re.search('<NextContinuationToken>([^<]+)<',t)
        if not m: return out
        tok=m[1].replace('&amp;','&')
P=['pdb/pdb_0000%d%s'%(a,b) for a in range(1,10) for b in '0123456789abcdefghijklmnopqrstuvwxyz']
seen={}; dup=collections.Counter(); names=collections.Counter(); size=collections.Counter(); num=collections.Counter(); sample=collections.defaultdict(list); T=0
with ThreadPoolExecutor(16) as ex:
    for L in ex.map(walk,P):
        for ds,f,e,s,k in L:
            T+=s
            g=re.sub(r'[1-9][0-9a-z]{3}(?=[_.-])','ID',f); size[ds,g]+=s; num[ds,g]+=1
            if len(sample[ds,g])<400: sample[ds,g].append(k)
            if (e,s) in seen: dup[ds]+=s; names[ds,g]+=s
            else: seen[e,s]=1
print('RR total %.1f duplicate %.1f'%(T/1e9,sum(dup.values())/1e9),{k:round(v/1e9,1) for k,v in dup.items()})
for (d,g),v in names.most_common(14): print('RR dup',d,g,'%.2f GB'%(v/1e9))
import random; random.seed(1)
for (d,g),v in size.most_common(22):
    r=None
    if not g.endswith(('jpg','jpeg','zip','gz','png')):
        a=b=0
        for k in random.sample(sample[d,g],min(12,len(sample[d,g]))): x=get(H+k,True); a+=len(x); b+=len(gzip.compress(x,6))
        r=round(b/a,2)
    print('RR big',d,g,num[d,g],'%.1f GB'%(v/1e9),'gzip',r)
