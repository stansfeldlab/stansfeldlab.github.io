import urllib.request,json,gzip,math,sys
from concurrent.futures import ThreadPoolExecutor
B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/%s/memprotmd/dppc/structures/'
def get(u):
    r=urllib.request.urlopen(u,timeout=90); b=r.read()
    return (gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode()
def one(p):
    try: t=get(B%p+'group_head.contacts.pdb')
    except Exception as e: return p,'ERR '+str(e)[:60]
    R=[];last=None;ats=set()
    for l in t.splitlines():
        if l[:4]!='ATOM': continue
        k=(l[21],l[22:27])
        if k!=last: R.append([l[17:20],l[21],int(l[22:26]),{}]); last=k
        a=l[12:16].strip(); ats.add(a); R[-1][3][a]=(float(l[30:38]),float(l[38:46]),float(l[46:54]))
    n=len(R); br=[]
    for i in range(1,n):
        a,b=R[i-1][3],R[i][3]
        if 'C' in a and 'N' in b: d=math.dist(a['C'],b['N']); lim=2.5
        else:
            x=a.get('CA') or a.get('BB') or next(iter(a.values())); y=b.get('CA') or b.get('BB') or next(iter(b.values())); d=math.dist(x,y); lim=6
        if d>lim: br.append((i,round(d,1)))
    seq=[r[0] for r in R]; k0=1
    for k in range(min(24,n//15),1,-1):
        if n%k==0 and all(seq[i]==seq[i-n//k] for i in range(n//k,n)): k0=k;break
    T=[i for i,r in enumerate(R) if 'H3' in r[3] or 'HN3' in r[3] or ('H1' in r[3] and 'H2' in r[3])]; E=[i+1 for i,r in enumerate(R) if {'OXT','OC2','OT2','O2'}&set(r[3])]
    ids=''.join(sorted({r[1] for r in R})).strip()
    return p,'n=%d chains=%s repeat=%d atoms=%s breaks=%s'%(n,ids or '-',k0,','.join(sorted(ats)[:6]),br[:12])+' nter=%s cter=%s'%(T[:40],E[:40])
ids=open('zz/ids.txt').read().split()
with ThreadPoolExecutor(8) as ex:
    for p,s in ex.map(one,ids): print('RR',p[-4:],s,flush=True)
try: print('HEAD',get(B%'pdb_00009zez'+'group_head.contacts.pdb')[:900])
except Exception as e: print(e)
