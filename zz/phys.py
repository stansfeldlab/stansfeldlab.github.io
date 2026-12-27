import urllib.request,urllib.parse,re,collections,time
from concurrent.futures import ThreadPoolExecutor
B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/?list-type=2&max-keys=1000'
def get(u):
    for w in(1,3,8,20):
        try: return urllib.request.urlopen(u,timeout=90).read().decode()
        except Exception as e: last=e; time.sleep(w)
    raise last
top=get(B+'&delimiter=/'); print('RR top',re.findall('<Prefix>([^<]+)</Prefix>',top),re.findall('<Key>([^<]+)</Key>',top)[:10])
pre=[p for p in re.findall('<CommonPrefixes><Prefix>([^<]+)</Prefix>',top) if p!='pdb/']
def walk(p):
    S=collections.defaultdict(lambda:[0,0]); ent=collections.defaultdict(set); tok=None
    while True:
        t=get(B+'&prefix='+urllib.parse.quote(p)+('&continuation-token='+urllib.parse.quote(tok,safe='') if tok else ''))
        for k,s in re.findall(r'<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>',t,re.S):
            q=k.split('/')
            d='/'.join(q[2:4]) if q[0]=='pdb' and len(q)>4 and q[2] in('memprotmd','ccd2md') else q[2] if q[0]=='pdb' and len(q)>3 else 'entry metadata' if q[0]=='pdb' else q[0]
            S[d][0]+=1; S[d][1]+=int(s)
            if q[0]=='pdb': ent[d].add(q[1])
            f=k.rsplit('.',1)[-1] if '.' in q[-1] else q[-1]; S['~'+d+' .'+f[:8]][0]+=1; S['~'+d+' .'+f[:8]][1]+=int(s)
        m=re.search('<NextContinuationToken>([^<]+)<',t)
        if not m: return S,ent
        tok=m[1].replace('&amp;','&')
P=['pdb/pdb_0000%d%s'%(a,b) for a in range(1,10) for b in '0123456789abcdefghijklmnopqrstuvwxyz']+pre
T=collections.defaultdict(lambda:[0,0]); E=collections.defaultdict(set)
with ThreadPoolExecutor(16) as ex:
    for S,e in ex.map(walk,P):
        for k,(n,b) in S.items(): T[k][0]+=n; T[k][1]+=b
        for k,v in e.items(): E[k]|=v
print('RR total',sum(v[0] for k,v in T.items() if k[0]!='~'),'objects %.3f TB'%(sum(v[1] for k,v in T.items() if k[0]!='~')/1e12),'entries',len(set().union(*E.values())))
for k,v in sorted(T.items(),key=lambda x:-x[1][1]):
    if k[0]!='~': print('RR %s objects %d GB %.1f entries %d MB/entry %.1f'%(k,v[0],v[1]/1e9,len(E.get(k,())),v[1]/1e6/max(1,len(E.get(k,())))))
for k,v in sorted(((k,v) for k,v in T.items() if k[0]=='~'),key=lambda x:-x[1][1])[:16]: print('RR',k,v[0],'%.1f GB'%(v[1]/1e9))
