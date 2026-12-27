#!/usr/bin/env python3
"""The chains of simulated entries that never had a per-residue table (ids.txt), for memprotmd/data/subunits.json.

Their 3D files often call every chain A. Chain ends are read from structures/at.pdb (terminal hydrogens and oxygens,
or a break in the backbone), and each stretch is matched to the full sequences of the deposited chains, so that the
pieces of one chain stay together. Prints one line an entry: residues, residues not matched ('miss'), and
[chain, first, last] in the order of the 3D file. subunits.json keeps those with 'miss' of 10 or less (27 December
2026: 158 of 186; the rest are mostly photosystems and respiratory complexes of 25 chains or more).
Needs the bucket and files.rcsb.org.   Usage: subunits.py
"""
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
K=6
def fit(q,seq):
    """(first, last+1) of the stretch of the chain's full sequence the segment covers, allowing gaps and mutations; or None.
    Positions of shared six-residue words, kept in increasing order; at least half of the segment must be covered"""
    n=len(q)
    if n<K+4:
        i=seq.find(q); return (i,i+n,1.0) if i>=0 else None
    at={}
    for i in range(len(seq)-K+1): at.setdefault(seq[i:i+K],[]).append(i)
    hits=[(i,h) for i in range(n-K+1) for h in at.get(q[i:i+K],())]
    if not hits: return None
    # longest increasing chain, favouring the same diagonal
    from collections import Counter
    d=Counter(h-i for i,h in hits); cov=set(); lo=None; keep=[]
    for diag,c in d.most_common(12):
        pts=[(i,h) for i,h in hits if h-i==diag]
        if keep and not all((i<a)==(h<b) for i,h in (pts[0],pts[-1]) for a,b in keep[:1]+keep[-1:]) : continue
        new={x for i,_ in pts for x in range(i,i+K)}
        if len(new-cov)<K: continue
        cov|=new; keep=sorted(keep+pts)
    if len(cov)<0.5*n: return None
    return max(0,min(h-i for i,h in keep[:1])), min(len(seq),keep[-1][1]+n-keep[-1][0]), len(cov)/n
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
LIP=re.compile('PC|PE|PG|SOL|HOH|TIP|WAT|NA|CL|CHOL|ION|W$')
def residues(p,f):
    R=[];last=None;non=0
    with urllib.request.urlopen(B%p+'memprotmd/dppc/structures/'+f,timeout=180) as r:
        raw=r.read()
    if raw[:2]==b'\x1f\x8b': raw=gzip.decompress(raw)
    for l in raw.decode().splitlines():
        if l[:4]!='ATOM' and l[:6]!='HETATM': continue
        nm=l[17:21].strip(); k=(l[21],l[22:27],nm)
        if k!=last:
            last=k; ok=len(nm)>=3 and (one3(nm)!='X') and nm not in('DPPC','POPC')
            if ok: R.append([nm,int(l[22:26]),set(),{}])
            elif R: non+=1
            if non>40: break
        if ok:
            a=l[12:16].strip(); R[-1][2].add(a)
            if a in('C','N'): R[-1][3][a]=(float(l[30:38]),float(l[38:46]),float(l[46:54]))
    return R
def one(p):
    try:
        for t in range(3):
            try: R=residues(p,'at.pdb'); W=residues(p,'web_vis.pdb'); break
            except Exception:
                if t==2: raise
    except Exception as e: return p,'FILEERR '+repr(e)[:90]
    n=len(R); same=len(W)==n and all(one3(a[0])==one3(b[0]) for a,b in zip(R,W)); run=int(same and all(r[1]==i+1 for i,r in enumerate(W)))
    if not run:
        k=next((i for i,r in enumerate(W) if r[1]!=i+1),None)
        why=' WHY at=%d web=%d same=%s first=%s'%(n,len(W),same,(k,[w[:2] for w in W[max(0,(k or 0)-1):(k or 0)+2]]))
    else: why=''
    st={0}|{i for i,r in enumerate(R) if 'H3' in r[2] or ('H1' in r[2] and 'H2' in r[2])}|{i+1 for i,r in enumerate(R) if {'OXT','OC2','OT2','O2'}&r[2] and i+1<n}
    st|={i for i in range(1,n) if 'C' in R[i-1][3] and 'N' in R[i][3] and 2.5<math.dist(R[i-1][3]['C'],R[i][3]['N'])}
    st=sorted(st); seg=[(a,b) for a,b in zip(st,st[1:]+[n])]; s=''.join(one3(r[0]) for r in R)
    try: ch=chains(p)
    except Exception as e: return p,'CIFERR '+repr(e)[:90]
    copies=[]      # [chain index, covered set, row]
    out=[]; miss=0; used=[0]*len(ch); cur=None
    for a,b in seg:
        q=s[a:b]; f=[fit(q,c[1]) for c in ch]
        def free(c):
            g=f[c[0]]; 
            return g and sum(x in c[1] for x in range(g[0],g[1]))<=0.2*(b-a)
        top=max([g[2] for g in f if g] or [0])
        if cur is not None and (b-a<K+4 or not top):
            g=f[cur[0]]
            if not top: miss+=b-a
            if g: cur[1].update(range(g[0],g[1]))
            cur[2][2]=b; continue
        if cur is not None and free(cur) and f[cur[0]][2]>=top-0.15:
            g=f[cur[0]]; cur[1].update(range(g[0],g[1])); cur[2][2]=b; continue
        c=[j for j in range(len(ch)) if f[j] and f[j][2]>=top-0.05]
        if not c:
            miss+=b-a; row=['?',a+1,b]; out.append(row); cur=None; continue
        j=min(c,key=lambda j:(used[j],j)); used[j]+=1
        row=[ch[j][0]+('' if used[j]==1 else '-%d'%used[j]),a+1,b]; out.append(row); cur=[j,set(range(f[j][0],f[j][1])),row]
    rep=1
    for k in range(min(60,n//15),1,-1):
        if n%k==0 and all(R[i][0]==R[i-n//k][0] for i in range(n//k,n)): rep=k; break
    names={r[0].split('-')[0] for r in out}
    if rep>1 and len(out)%rep and len(names)==1:
        c=names.pop(); out=[[c if x==0 else '%s-%d'%(c,x+1),x*n//rep+1,(x+1)*n//rep] for x in range(rep)]
    return p,'n=%d run=%d miss=%d rep=%d dep=%d got=%d %s'%(n,run,miss,rep,len(ch),len(out),json.dumps(out,separators=(',',':'))+why)
ids=open(__file__.replace('subunits.py','ids.txt')).read().split()
with ThreadPoolExecutor(3) as ex:
    for p,s in ex.map(one,ids): print('RR',p[-4:],s,flush=True)
