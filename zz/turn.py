"""Turn a coarse-grained protein so that its hydrophobic helices point along z, as the two-belt search does."""
import sys; sys.path.insert(0,'tools/memprotmd-systems')
import numpy as np, posecheck
src,dst=sys.argv[1:3]
xyz,names=posecheck.read_beads(src); ax=np.array(posecheck.helix_axes(xyz,names)); w,v=np.linalg.eigh(ax.T@ax); n=v[:,-1]
z=np.array([0,0,1.]); c=n@z; k=np.cross(n,z); K=np.array([[0,-k[2],k[1]],[k[2],0,-k[0]],[-k[1],k[0],0]]); R=np.eye(3)+K+K@K/(1+c) if c>-.999 else np.diag([1,-1,-1])
print('RR turned: helices',len(ax),'order %.2f'%np.sqrt(w[-1]/len(ax)),'angle %.0f'%np.degrees(np.arccos(abs(c))))
L=open(src).read().split('\n'); P=[i for i,l in enumerate(L) if l[:4]=='ATOM']; X=np.array([[float(L[i][30:38]),float(L[i][38:46]),float(L[i][46:54])] for i in P]); X=(X-X.mean(0))@R.T
for i,x in zip(P,X): L[i]=L[i][:30]+'%8.3f%8.3f%8.3f'%tuple(x)+L[i][54:]
open(dst,'w').write('\n'.join(L))
