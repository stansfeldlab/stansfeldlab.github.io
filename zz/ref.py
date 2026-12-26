import sys,json,csv,io,collections,time,gzip,base64
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path.insert(0,'.github/memprotmd'); import snapshot as S
from residues import fetch
def f(x):
    try: return float(x)
    except (TypeError,ValueError): return np.nan
def opm(p):
    c=p[-4:]
    for u in ('https://opm-assets.storage.googleapis.com/pdb/%s.pdb','https://storage.googleapis.com/opm-assets/pdb/%s.pdb'):
        t=fetch(u%c)
        if t and b'ATOM' in t: break
    else: return None
    o={}
    for l in t.decode('latin1').splitlines():
        if l[:4]=='ATOM' and l[12:16].strip()=='CA': o.setdefault((l[21],l[22:27].strip()),f(l[46:54]))
        if l.startswith('ENDMDL'): break
    return o
def one(a):
    p,w=a
    try:
        b=S.BUCKET+p+'/'; prot,lip=S.read_system(S.get(b+S.BUILT+'/web.pdb').decode()); am=list(csv.DictReader(io.StringIO(S.get(b+S.BUILT+'/build/author-map.tsv').decode()),delimiter='\t'))
        mid,_,_=S.bilayer(lip); C={}
        for (rn,at),m in zip(prot,am):
            k=(m['auth_asym_id'],m['auth_seq_id']+(m['pdbx_PDB_ins_code'] or '').strip('?. ')); C.setdefault(k,dict(at).get('CA',(0,0,np.nan))[2]-mid)
        M={};mm=[]
        for r in csv.DictReader(io.StringIO(S.get(b+'memprotmd/dppc/contacts/by_resid_postprocess.csv').decode('utf-8','replace'))):
            M.setdefault((r['chainID'],r['resSeq']+(r.get('iCode') or '').strip()),f(r['z'])); mm.append((f(r['leaflet_upper'])+f(r['leaflet_lower']))/2)
        s=np.nanmedian(mm); M={k:v-s for k,v in M.items()}
        out=dict(p=p,who=w)
        O=opm(p)
        def cmp(X,Y):
            k=[q for q in X if q in Y and np.isfinite(X[q]) and np.isfinite(Y[q])]
            if len(k)<30: return None
            x=np.array([X[q] for q in k]);y=np.array([Y[q] for q in k]); y=y*np.sign(np.corrcoef(x,y)[0,1] or 1); c=np.abs(x)<20; return round(float(np.median(np.abs(x-y)[c])),1) if c.sum()>5 else None
        if O: out['opmC'],out['opmM'],out['CM']=cmp(O,C),cmp(O,M),cmp(M,C)
        # UniProt transmembrane segments, through SIFTS
        try:
            j=json.loads(fetch('https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/'+p[-4:]))[p[-4:]]['UniProt']; mids=[]
            for acc,v in j.items():
                u=json.loads(fetch('https://rest.uniprot.org/uniprotkb/%s.json?fields=ft_transmem'%acc)).get('features',[])
                for g in v['mappings']:
                    off=(g['start'].get('author_residue_number'),g['unp_start'])
                    if off[0] is None: continue
                    for t in u:
                        c=(t['location']['start']['value']+t['location']['end']['value'])//2-off[1]+off[0]; k=(g['chain_id'],str(c))
                        if k in C and k in M and np.isfinite(C[k]) and np.isfinite(M[k]): mids.append((abs(C[k]),abs(M[k])))
            if len(mids)>=2: q=np.array(mids); out['uC'],out['uM'],out['uN']=round(float(np.median(q[:,0])),1),round(float(np.median(q[:,1])),1),len(q)
        except Exception as e: out['ue']=str(e)[:40]
        return out
    except Exception as e: return dict(p=p,who=w,err='%s %s'%(type(e).__name__,str(e)[:80]))
if __name__=='__main__':
    W=json.load(open('zz/w.json'))
    with ProcessPoolExecutor(4) as ex: R=list(ex.map(one,W.items()))
    s=base64.b64encode(gzip.compress(json.dumps(R).encode(),9)).decode(); print()
    for i in range(0,len(s),8000): print('D|ref|%d|%s'%(i//8000,s[i:i+8000]))
