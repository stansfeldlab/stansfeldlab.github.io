import json,re,urllib.request,urllib.parse,gzip,collections
from concurrent.futures import ThreadPoolExecutor
S='https://memprotmd-data.s3.eu-north-1.amazonaws.com/'
def raw(u):
    for a in range(4):
        try: b=urllib.request.urlopen(u,timeout=200).read(); return gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b
        except urllib.error.HTTPError as e:
            if e.code in(403,404) or a==3: raise
        except OSError:
            if a==3: raise
def ls(k):
    out,t=[], ''
    while 1:
        x=raw(S+'?list-type=2&prefix='+urllib.parse.quote(f'pdb/{k}/memprotmd/dppc/')+('&continuation-token='+urllib.parse.quote(t) if t else '')).decode()
        out+=[(a.split('/memprotmd/dppc/')[1],int(b)) for a,b in re.findall(r'<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>',x)]
        m=re.search(r'<NextContinuationToken>([^<]+)',x)
        if not m: return out
        t=m[1]
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
for i in ('7zm7','8ec0','1py6'): print('RR files',i,ls('pdb_0000'+i))
def one(k):
    try: t=raw(S+f'pdb/{k}/memprotmd/dppc/structures/web_vis.pdb').decode('utf-8','replace')
    except Exception as e: return k,'ERR'
    c=collections.Counter(l[17:21].strip() for l in t.split('\n') if l[:4] in('ATOM','HETA'))
    lip=c.get('DPP',0)+c.get('DPPC',0)
    try: urllib.request.urlopen(urllib.request.Request(S+f'pdb/{k}/memprotmd/dppc/contacts/by_resid_postprocess.csv',method='HEAD'),timeout=60); con=1
    except urllib.error.HTTPError: con=0
    except OSError: con=-1
    return k,lip,con,t.count('\nATOM')
ks=[r[0] for r in idx['pdb'] if r[0] not in pend]
with ThreadPoolExecutor(40) as p: r=list(p.map(one,ks))
print('RR n',len(r),[x[0] for x in r if x[1]=='ERR'])
nl=[x for x in r if x[1]!='ERR' and x[1]==0]; print('RR nolipid',len(nl),nl)
nc=[x for x in r if x[1]!='ERR' and x[2]==0]; print('RR nocontacts',len(nc),' '.join(x[0][8:] for x in nc))
print('RR 7zm7',[x for x in r if x[0].endswith('7zm7')])
