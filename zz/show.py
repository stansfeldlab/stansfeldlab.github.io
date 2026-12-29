import sys,re,json,io,base64,os
sys.path.insert(0,'zz'); from unbend import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
i,w=sys.argv[1:3]; H=set('ALA ILE LEU MET PHE VAL TRP TYR GLY CYS'.split())
E=lambda p:{m[0]:float(m[1]) for m in re.findall(r'^(\S+?)(?: \(.*?\))?: (-?[\d.]+)',open(p).read(),re.M)}
fig,ax=plt.subplots(3,1,figsize=(11,13)); S=json.load(open(w+'/un.pdb.json'))
def pan(a,pdb,dumxyz,t):
    L,X,D=read(pdb); P=X[~D]; r=[l[17:20] for l,d in zip(L,D) if not d]; h=np.array([q in H for q in r]); bb=np.array([l[12:16].strip()!='BB' for l,d in zip(L,D) if not d]); m=bb
    a.scatter(P[m&~h,0],P[m&~h,2],s=2,c='#bbbbbb',lw=0); a.scatter(P[m&h,0],P[m&h,2],s=3,c='#e08a1e',lw=0)
    b=np.abs(dumxyz[:,1])<6; a.scatter(dumxyz[b,0],dumxyz[b,2],s=7,c='#1f4fa8',lw=0); a.set_aspect('equal'); a.set_ylim(-110,110); a.set_title(t); a.set_ylabel('z (Å)')
def info(p): t=open(p).read(); return float(re.search(r'Potential Energy \(rel\): (\S+)',t)[1]),re.search(r'\n(\S+)\n?\s*$',t)
ef,ec=info(w+'/mf/Rank_1/info_rank_1.txt')[0],info(w+'/mc/Rank_1/info_rank_1.txt')[0]
A,B=E(w+'/df/Energy.txt'),E(w+'/dc/Energy.txt')
sh=lambda d:float(np.load(d+'/Membrane_Data/Z_change.npz')['arr_0'])
def dev(d):
    p=np.load(d+'/Membrane_Data/Membrane_pos.npz')['arr_0']; return float(np.abs(p[...,0]).max()),float(np.sqrt((p[...,0]**2).mean()))
print('RR',i,'MemPrO energy flat',ef,'curved',ec,'| MemPrOD flat: rel_def',A.get('rel_def'),'gain',A.get('gain'),'max/rms',dev(w+'/df'),'| unbent: rel_def',B.get('rel_def'),'gain',B.get('gain'),'max/rms',dev(w+'/dc'))
_,x,d=read(w+'/mc/Rank_1/oriented_rank_1.pdb'); pan(ax[0],w+'/mf/Rank_1/oriented_rank_1.pdb',read(w+'/df/Deformations.pdb')[1],f'{i.upper()}: today, flat reference (MemPrOD)')
pan(ax[1],w+'/mc/Rank_1/oriented_rank_1.pdb',x[d],f'MemPrO -c: sphere of radius {S["radius"]:.0f} Å, no deformations')
pan(ax[2],w+'/mc/Rank_1/oriented_rank_1.pdb',bend(read(w+'/dc/Deformations.pdb')[1],max(S['k'],1e-6),S['s']),'Prototype: MemPrOD about that sphere'); ax[2].set_xlabel('x (Å)')
plt.tight_layout(); b=io.BytesIO(); plt.savefig(b,format='png',dpi=75); x=base64.b64encode(b.getvalue()).decode(); print()
for q in range(0,len(x),8000): print('D|%s|%d|%s'%(i,q//8000,x[q:q+8000]))
