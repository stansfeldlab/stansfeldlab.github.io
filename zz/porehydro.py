import sys, json, gzip, urllib.request
import numpy as np
AA=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS HSD HSE HSP ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
VDW={'C':1.70,'N':1.55,'O':1.52,'S':1.80,'P':1.80,'H':1.20}
def el(l):
    e=l[76:78].strip().upper()
    if not e: e=l[12:16].strip()[0]
    return e[0] if e[0] in VDW else 'C'
def get(u):
    b=urllib.request.urlopen(u,timeout=240).read(); return (gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode('utf-8','replace')
def load(pid):
    for kind in ('ccd2md','memprotmd'):
        B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000%s/%s/dppc/%%s'%(pid,kind)
        try: meta=json.loads(get(B%'metadata.json'))
        except Exception: continue
        return kind, meta, get(B%meta['viewer']['path'])
    return None,None,None
for pid in sys.argv[1:]:
    kind, meta, t = load(pid)
    if t is None: print('RR',pid,'no build'); continue
    P=[];Pe=[];L=[];Le=[];PH=[]
    for l in t.splitlines():
        if l[:6] not in ('ATOM  ','HETATM'): continue
        res=l[17:20].strip(); a=l[12:16].strip()
        try: x=(float(l[30:38]),float(l[38:46]),float(l[46:54]))
        except ValueError: continue
        if res in AA: P.append(x); Pe.append(el(l))
        else:
            L.append(x); Le.append(el(l))
            if a in ('P','P8','PO4','P1'): PH.append(x[2])
    P=np.array(P); L=np.array(L).reshape(-1,3); Pe=np.array(Pe); Le=np.array(Le)
    PH=np.array(PH)
    axis=P[:,:2].mean(0)
    rP=np.linalg.norm(P[:,:2]-axis,axis=1); rL=np.linalg.norm(L[:,:2]-axis,axis=1) if len(L) else np.array([])
    # membrane core from phosphate planes
    if len(PH)>20:
        lo=PH[PH<np.median(PH)]; hi=PH[PH>=np.median(PH)]
        core=(np.median(lo)+np.median(hi))/2; half=(np.median(hi)-np.median(lo))/2
    else: core, half = P[:,2].mean(), 15.0
    print('RR',pid,kind,'| membrane centre %.1f, phosphate half-spacing %.1f | protein z %.0f..%.0f | %d non-protein atoms'%(core,half,P[:,2].min(),P[:,2].max(),len(L)))
    rows=[]
    for z0 in np.arange(core-half-4, core+half+4, 2.0):
        m=(P[:,2]>=z0)&(P[:,2]<z0+2.0)
        if m.sum()<10: continue
        # pore radius: nearest protein atom surface to the axis
        d=rP[m]-np.array([VDW[e] for e in Pe[m]])
        rad=max(d.min(),0.0)
        lin=m&(rP< rad+6.0)
        apol=float(np.mean(np.isin(Pe[lin],['C','S']))) if lin.sum() else float('nan')
        nl=int(((L[:,2]>=z0)&(L[:,2]<z0+2.0)&(rL<max(rad,2.0)+2.0)).sum()) if len(L) else 0
        rows.append((z0+1-core, rad, apol, lin.sum(), nl))
    print('RR',pid,'z_rel  pore_r  apolar_frac  n_lining  n_lipid_atoms_in_pore')
    for r in rows: print('RR',pid,'%6.1f %6.1f %10.2f %8d %6d'%r)
    core_rows=[r for r in rows if abs(r[0])<=half-2]
    if core_rows:
        print('RR',pid,'CORE summary: min pore r %.1f, mean pore r %.1f, mean apolar %.2f, lipid atoms in pore %d'%(
            min(r[1] for r in core_rows), np.mean([r[1] for r in core_rows]), np.nanmean([r[2] for r in core_rows]), sum(r[4] for r in core_rows)))
