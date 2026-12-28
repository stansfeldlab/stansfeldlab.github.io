import json,glob,urllib.request,gzip,collections
from concurrent.futures import ThreadPoolExecutor
AA=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS HSD HSE HSP HID HIE HIP ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL CYM CYX CYH ASH GLH LYN LYSH LSN MSE'.split())
B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/'
def get(u):
    for a in range(4):
        try: b=urllib.request.urlopen(u,timeout=300).read(); break
        except urllib.error.HTTPError as e:
            if e.code in(403,404) or a==3: raise
        except OSError:
            if a==3: raise
    return (gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode('utf-8','replace')
idx=json.load(open('memprotmd/data/index.json')); pend=set(idx['pending'])
ks=[f.split('/')[-1][:-5] for f in glob.glob('memprotmd/data/entries/*.json')]
def look(k):
    try: t=get(B+k+('/ccd2md/dppc/web.pdb' if k in pend else '/memprotmd/dppc/structures/web_vis.pdb'))
    except Exception as e: return k,'ERR '+str(e)[:60]
    at=None; m=0; jumps=[]; prev=None; h=[]; s=[]; bad=False; ns=[]
    for l in t.split('\n'):
        if l[:5]=='HELIX': h.append((l[21:25],l[33:37]))
        elif l[:5]=='SHEET': s.append((l[22:26],l[33:37]))
        elif l[:4]=='ATOM' and l[17:20] in AA and l[17:27]!=at:
            at=l[17:27]; m+=1
            try: n=int(l[22:26])
            except ValueError: n=-1
            if n!=m: bad=True
            if prev is not None and n!=prev+1: jumps.append((m,prev,n))
            prev=n; ns.append(n)
    def I(v):
        try: return int(v)
        except ValueError: return None
    cov=set()
    for b,e in h+s:
        b,e=I(b),I(e)
        if b and e and b<=e: cov|=set(range(b,e+1))
    frac=len([x for x in range(1,m+1) if x in cov])/max(m,1); tail=len([x for x in range(m*3//4,m+1) if x in cov])/max(1,m-m*3//4)
    return k,m,bad,len(jumps),jumps[:4],len(h),len(s),round(frac,2),round(tail,2),h[-2:],sum(1 for b,e in h if I(b) is None or I(e) is None or I(b)>I(e))
with ThreadPoolExecutor(40) as p: r=list(p.map(look,ks))
ok=[x for x in r if len(x)>2]; print('RR read',len(ok),'err',len(r)-len(ok),[x for x in r if len(x)==2][:3])
print('RR 8ec0',[x for x in ok if x[0].endswith('8ec0')])
print('RR over9999',[(x[0],x[1],x[0] in pend) for x in ok if x[1]>9999])
sim=[x for x in ok if x[0] not in pend]
bad=[x for x in sim if x[2]]; print('RR sims renumbered',len(bad))
for x in sorted(bad,key=lambda x:-x[1])[:25]: print('RR B',x)
norec=[x for x in sim if not x[5]+x[6]]; print('RR no records',len(norec))
low=[x for x in sim if x[5]+x[6] and x[7]>=.3 and x[8]<.1]; print('RR last quarter bare',len(low),[(x[0],x[1],x[7],x[8]) for x in sorted(low,key=lambda x:-x[1])[:25]])
low2=[x for x in sim if x[5]+x[6] and x[7]<.3]; print('RR low cover',len(low2),[(x[0],x[1],x[7]) for x in sorted(low2,key=lambda x:-x[1])[:25]])
