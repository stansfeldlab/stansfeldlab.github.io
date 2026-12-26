import glob,re,os
import numpy as np
from scipy.spatial import cKDTree
def show(d):
    print('LOOK ==',d)
    for f in sorted(glob.glob(d+'/**/trial*.log',recursive=True)):
        t=open(f,errors='replace').read().replace('\r','\n').split('\n')
        print('LOOK --',os.path.basename(f),len(t))
        k=[i for i,l in enumerate(t) if re.search(r'Fmax|Maximum force|Potential Energy|converged|did not converge|Largest|mdrun -deff|grompp -c|martinize2|elastic|moleculetype|molecule_\d+\.itp|identical|clash|Step +\d+, time',l)]
        out=[]
        for i in k:
            l=t[i].strip()[:210]
            if not re.match(r'Step=',l) : out.append(l)
        for l in out[:26]+['...']+out[-10:]: print('LOOK  ',l)
    for p in glob.glob(d+'/**/*-prepared.pdb',recursive=True):
        at=[(l[12:16].strip(),l[17:20],l[21],int(l[22:26]),(float(l[30:38]),float(l[38:46]),float(l[46:54]))) for l in open(p) if l.startswith('ATOM') and l[12:16].strip()[0]!='H' and not l[12:16].strip()[0].isdigit()]
        x=np.array([a[4] for a in at]); tr=cKDTree(x); q=[(np.linalg.norm(x[i]-x[j]),i,j) for i,j in tr.query_pairs(2.0) if (at[i][2],at[i][3])!=(at[j][2],at[j][3]) and not {at[i][0],at[j][0]}=={'C','N'} and not (at[i][0]=='SG' and at[j][0]=='SG')]
        q.sort(); print('LOOK close contacts under 2.0 A between residues:',len(q),[(round(float(r),2),at[i][:4],at[j][:4]) for r,i,j in q[:12]])
        # CG centre-of-mass style overlap
        res={}
        for a in at: res.setdefault(a[2:4],[]).append(a[4])
        ks=list(res); c=np.array([np.mean(res[k],0) for k in ks]); print('LOOK residue centres under 2.5 A:',[(ks[i],ks[j]) for i,j in cKDTree(c).query_pairs(2.5)][:10])
for d in sorted(glob.glob('b/*')): show(d)
