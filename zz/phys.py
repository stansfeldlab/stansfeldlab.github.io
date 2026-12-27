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
E=collections.defaultdict(lambda:collections.defaultdict(int)); old=collections.defaultdict(set); when={}
with ThreadPoolExecutor(16) as ex:
    for L in ex.map(walk,P):
        for ds,f,e,sz,k in L:
            p=k.split('/')[1]; E[p][ds]+=sz
            if f=='ffbonded.itp': old[ds].add(p)
import statistics as st
sim={p for p,v in E.items() if v.get('memprotmd/dppc',0)>1e6}
for ds in('ccd2md/dppc','ccd2md/physiological'):
    for nm,cond in(('old style',lambda p:p in old[ds]),('new style',lambda p:p not in old[ds])):
        for w,c2 in(('simulated',lambda p:p in sim),('not simulated',lambda p:p not in sim)):
            v=[x[ds]/1e6 for p,x in E.items() if x.get(ds,0)>2e5 and cond(p) and c2(p)]
            if v: print('RR',ds,nm,w,len(v),'mean %.1f MB median %.1f total %.1f GB'%(st.mean(v),st.median(v),sum(v)/1e3))
v=[(x.get('mempro',0)+x.get('memprod',0)+x.get('input',0)+x.get('entry',0))/1e6 for p,x in E.items() if p not in sim]; print('RR other per new entry %.1f MB'%st.mean(v),len(v),'sim',len(sim),'both',sum(1 for p in sim if E[p].get('ccd2md/dppc',0)>2e5))
v=[(x.get('mempro',0)+x.get('memprod',0))/1e6 for p,x in E.items() if p in sim and x.get('ccd2md/dppc',0)>2e5]; print('RR mempro+d per sim entry %.1f'%st.mean(v))
