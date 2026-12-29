"""After a CG build: heights of the phosphates along the normal of MemPrO's sphere, near the protein and far off, against MemPrOD's; a picture."""
import sys,glob,os,io,base64,re
import numpy as np
from memprod.MemPrOD import unroll,roll
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
i,rank=sys.argv[1:3]; k=float(np.load(rank+'/Deformations/Membrane_Data/Curvature.npz')['arr_0']) if os.path.exists(rank+'/Deformations/Membrane_Data/Curvature.npz') else 0.0
def pdb(f): 
    L=[l for l in open(f) if l[:4]=='ATOM' and l[17:20]!='DUM']; return L,np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in L])
def gro(f):
    L=open(f).read().split('\n'); n=int(L[1]); r=np.array([l[5:10].strip() for l in L[2:2+n]]); a=np.array([l[10:15].strip() for l in L[2:2+n]])
    return r,a,10*np.array([[float(l[20:28]),float(l[28:36]),float(l[36:44])] for l in L[2:2+n]]),10*np.array([float(v) for v in L[2+n].split()[:3]])
L,P=pdb(rank+'/oriented_rank_1.pdb'); bb=np.array([l[12:16].strip()=='BB' for l in L]); M=np.load(rank+'/Deformations/Membrane_Data/Membrane_pos.npz')['arr_0']; x=np.load(rank+'/Deformations/Membrane_Data/Xlin.npz')['arr_0']; y=np.load(rank+'/Deformations/Membrane_Data/Ylin.npz')['arr_0']; rot=np.load(rank+'/Deformations/Membrane_Data/Rotation_matrix.npz')['arr_0']; zch=float(np.load(rank+'/Deformations/Membrane_Data/Z_change.npz')['arr_0'])
print('RR',i,'curvature',k,'z change',round(zch,2),'thickness',M[...,1].min().round(1),M[...,1].max().round(1),'midplane',M[...,0].min().round(1),M[...,0].max().round(1))
fs=sys.argv[3:]; fig,ax=plt.subplots(len(fs),2,figsize=(14,5.4*len(fs)),squeeze=False)
for row,f in enumerate(fs):
    if not os.path.exists(f): print('RR missing',f); continue
    r,a,X,box=gro(f); B=X[:len(L)][bb]; T=P[bb] # protein first, in order
    B=B-box*np.round((B-B[len(B)//2])/box)
    c0,c1=B.mean(0),T.mean(0); u,s,vt=np.linalg.svd((B-c0).T@(T-c1)); R=u@np.diag([1,1,np.sign(np.linalg.det(u@vt))])@vt; fitd=np.sqrt((((B-c0)@R+c1-T)**2).sum(1).mean())
    X=X-box*np.round((X-c0)/box); Q=(X-c0)@R+c1; po=a=='PO4'; tl=np.isin(a,['C3A','C3B','C4A','C4B'])&~np.isin(r,['LYS'])&(np.arange(len(a))>=len(L)); wa=r=='W'
    U=unroll(Q[po],k); G=unroll(Q[tl],k); PU=unroll(P,k); near=np.abs(PU[:,2])<20
    from scipy.spatial import cKDTree
    d=cKDTree(PU[near,:2]).query(U[:,:2])[0]; midh=np.array([G[j,2].mean() if len(j) else np.nan for j in cKDTree(G[:,:2]).query_ball_point(U[:,:2],12)]); up=U[:,2]>midh
    ru=(rot@np.c_[U[:,:2],np.zeros(len(U))].T).T; ix=np.clip(((ru[:,0]-x[0])/(x[-1]-x[0])*(len(x)-1)).round().astype(int),0,len(x)-1); iy=np.clip(((ru[:,1]-y[0])/(y[-1]-y[0])*(len(y)-1)).round().astype(int),0,len(y)-1); inside=(np.abs(ru[:,0])<x[-1])&(np.abs(ru[:,1])<y[-1])
    pred=M[ix,iy,0]+np.where(up,.5,-.5)*(M[ix,iy,1]+10)
    print('RR',i,os.path.basename(f),'box',box.round(0),'protein rmsd to the pose %.1f A'%fitd,'beads',len(a))
    for lo,hi in ((0,10),(10,20),(20,40)):
        m=inside&(d>=lo)&(d<hi); print('RR   %2d-%2d A from the protein: %d up %d low; height %.1f / %.1f, MemPrOD %.1f / %.1f; correlation %.2f'%(lo,hi,(m&up).sum(),(m&~up).sum(),U[m&up,2].mean(),U[m&~up,2].mean(),pred[m&up].mean(),pred[m&~up].mean(),np.corrcoef(U[m,2]-np.where(up[m],U[m&up,2].mean(),U[m&~up,2].mean()),pred[m]-np.where(up[m],pred[m&up].mean(),pred[m&~up].mean()))[0,1]))
    uq=unroll(Q,k); core=wa&(np.abs(uq[:,2])<6)&(np.hypot(uq[:,0],uq[:,1])<np.hypot(PU[near,0],PU[near,1]).max()*0.8); cu=uq[core]; dw=cKDTree(PU[near,:2]).query(cu[:,:2])[0] if core.any() else np.array([]); print('RR   water beads in the membrane core more than 15 A from the protein:',int((dw>15).sum()))
    for c,(p,q) in enumerate(((0,1),(1,0))):
        g=ax[row][c]
        for m,col,sz in ((wa,'#cfe3f5',1),(tl,'#d9d2b0',2),(po,'#1f4fa8',6)):
            z=m&(np.abs(Q[:,q])<12); g.scatter(Q[z,p],Q[z,2],s=sz,c=col,lw=0)
        z=np.zeros(len(a),bool); z[:len(L)]=True; z&=np.abs(Q[:,q])<12; g.scatter(Q[z,p],Q[z,2],s=3,c='#e08a1e',lw=0); g.set_aspect('equal'); g.set_xlim(-210,210); g.set_ylim(-130,170); g.set_title(f'{i.upper()} {os.path.basename(f)}'); g.set_xlabel('xy'[p]+' (Å)')
plt.tight_layout(); b=io.BytesIO(); plt.savefig(b,format='jpeg',dpi=62); s=base64.b64encode(b.getvalue()).decode(); print()
for q in range(0,len(s),8000): print('D|%s|%d|%s'%(i,q//8000,s[q:q+8000]))
