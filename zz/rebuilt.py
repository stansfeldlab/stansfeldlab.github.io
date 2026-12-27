import urllib.request,json,gzip,math,sys,re,subprocess
subprocess.run([sys.executable,'-m','pip','-q','install','gemmi==0.7.5'],check=True)
import gemmi
from concurrent.futures import ThreadPoolExecutor
B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/%s/'
def get(u):
    b=urllib.request.urlopen(u,timeout=120).read()
    return (gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode()
X={'HIE':'H','HID':'H','HIP':'H','HSD':'H','HSE':'H','HSP':'H','CYX':'C','CYM':'C','ASH':'D','GLH':'E','LYN':'K','LSN':'K','MSE':'M','CYSH':'C','ARGN':'R'}
def one3(r):
    if r in X: return X[r]
    q=gemmi.find_tabulated_residue(r); c=q.one_letter_code.upper() if q else 'X'
    return c if c.strip() else 'X'
def fit(seg,seq,lo):
    """first place at or after lo where the segment lies, allowing one difference in ten"""
    n=len(seg); bad=max(0,n//10)
    i=seq.find(seg,lo)
    if i>=0: return i
    if n<8: return -1
    for i in range(lo,len(seq)-n+1):
        m=0
        for a,b in zip(seg,seq[i:i+n]):
            if a!=b and a!='X' and b!='X':
                m+=1
                if m>bad: break
        else: return i
    return -1
def chains(p):
    d=gemmi.cif.read_string(get('https://files.rcsb.org/download/%s.cif'%p[-4:].upper())).sole_block()
    st=gemmi.make_structure_from_block(d); st.setup_entities(); ent={}
    for e in st.entities:
        if e.entity_type==gemmi.EntityType.Polymer and 'Peptide' in e.polymer_type.name:
            for s in e.subchains: ent[s]=''.join(one3(gemmi.Entity.first_mon(r)) for r in e.full_sequence)
    out=[]
    for c in st[0]:
        for s in c.subchains():
            if s.subchain_id() in ent: out.append((c.name,ent[s.subchain_id()]))
    return out
def one(p):
    try: t=get(B%p+'memprotmd/dppc/structures/group_head.contacts.pdb')
    except Exception as e:
        try: m=json.loads(get(B%p+'metadata.json')); return p,'NOFILE '+json.dumps(m)[:600]
        except Exception as e2: return p,'NOFILE '+str(e2)[:60]
    R=[];last=None
    for l in t.splitlines():
        if l[:4]!='ATOM': continue
        k=(l[21],l[22:27])
        if k!=last: R.append([l[17:21].strip(),int(l[22:26]),set()]); last=k
        R[-1][2].add(l[12:16].strip())
    n=len(R); run=all(r[1]==(i+1) for i,r in enumerate(R))
    st={0}|{i for i,r in enumerate(R) if 'H3' in r[2] or ('H1' in r[2] and 'H2' in r[2])}|{i+1 for i,r in enumerate(R) if {'OXT','OC2','OT2','O2'}&r[2] and i+1<n}
    st=sorted(st); seg=[(a,b) for a,b in zip(st,st[1:]+[n])]; s=''.join(one3(r[0]) for r in R)
    try: ch=chains(p)
    except Exception as e: return p,'CIFERR '+repr(e)[:90]
    used=[0]*len(ch); cur=None; pos=0; out=[]; miss=0
    for a,b in seg:
        q=s[a:b]
        if cur is not None:
            i=fit(q,ch[cur][1],pos)
            if i>=0: out[-1][2]=b; pos=i+len(q); continue
        best=None
        for j in sorted(range(len(ch)),key=lambda j:(used[j],j)):
            i=fit(q,ch[j][1],0)
            if i>=0: best=(j,i); break
        if best is None or (b-a<8 and cur is not None and False):
            miss+=b-a
            if out: out[-1][2]=b
            else: out.append(['?',a+1,b])
            continue
        cur,i=best; used[cur]+=1; pos=i+len(q); out.append([ch[cur][0]+('' if used[cur]==1 else '-%d'%used[cur]),a+1,b])
    return p,'n=%d run=%d miss=%d dep=%d got=%d %s'%(n,run,miss,len(ch),len(out),json.dumps(out,separators=(',',':')))
ids=open('zz/ids.txt').read().split()
with ThreadPoolExecutor(4) as ex:
    for p,s in ex.map(one,ids): print('RR',p[-4:],s,flush=True)
