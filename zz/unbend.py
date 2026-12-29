"""Prototype: MemPrOD on a curved membrane. Beads go from (x,y,z) about MemPrO's sphere to (u,v,w): w = height along the
sphere's normal, (u,v) = distance along the sphere from the axis. MemPrOD then sees a flat reference membrane."""
import sys,re,json
import numpy as np
def read(p):
    L=[l for l in open(p) if l[:4]=='ATOM' or l[:6]=='HETATM']
    X=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in L]); D=np.array([l[17:20]=='DUM' for l in L]); return L,X,D
def sphere(info,D):
    k=float(re.search(r'curvature \(-c\): (\S+)',open(info).read())[1]); r=np.hypot(D[:,0],D[:,1])
    q=np.quantile(r,[.3,.8]); s=1 if D[r>q[1],2].mean()<D[r<q[0],2].mean() else -1
    return abs(k),s,k
def flat(X,k,s):
    R=1/k; d=X-np.array([0,0,-s*R]); rho=np.linalg.norm(d,axis=1); th=np.arccos(np.clip(s*d[:,2]/rho,-1,1)); r=np.hypot(X[:,0],X[:,1])+1e-12
    return np.c_[R*th*X[:,0]/r,R*th*X[:,1]/r,s*(rho-R)]
def bend(U,k,s):
    R=1/k; a=np.hypot(U[:,0],U[:,1])+1e-12; th=a/R; rho=R+s*U[:,2]
    return np.c_[rho*np.sin(th)*U[:,0]/a,rho*np.sin(th)*U[:,1]/a,s*(rho*np.cos(th)-R)]
if __name__=='__main__':
    pdb,info,out=sys.argv[1:4]; L,X,D=read(pdb); k,s,raw=sphere(info,X[D])
    json.dump(dict(k=k,s=s,info_k=raw,radius=1/max(k,1e-9)),open(out+'.json','w'))
    print('RR sphere radius %.0f A, direction from the drawn membrane %+d, sign in the info file %+d'%(1/max(k,1e-9),s,np.sign(raw)))
    P=X[~D]; U=flat(P,max(k,1e-6),s); print('RR round trip %.4f A'%np.abs(bend(U,max(k,1e-6),s)-P).max())
    with open(out,'w') as f:
        for l,u in zip([l for l,d in zip(L,D) if not d],U): f.write(l[:30]+'%8.3f%8.3f%8.3f'%tuple(u)+l[54:])
