import numpy as np
from scipy.spatial import cKDTree
from scipy import ndimage
RB=(2.5,3.0,3.5,4.0)
def flood(pxyz,who,lxyz,nl,half):
    """share of each lipid's atoms (between the phosphate planes) that the bulk membrane cannot reach sideways"""
    core=pxyz[np.abs(pxyz[:,2])<half+6]
    lo=core[:,:2].min(0)-12; n=np.ceil(core[:,:2].max(0)+12-lo).astype(int)+1
    gx,gy=np.meshgrid(np.arange(n[0]),np.arange(n[1]),indexing='ij')
    tree=cKDTree(core); use=np.abs(lxyz[:,2])<half
    lev=np.round(lxyz[:,2]).astype(int); ij=np.round(lxyz[:,:2]-lo).astype(int)
    on=((ij>=0)&(ij<n)).all(1)
    ins=np.zeros((len(RB),len(lxyz)),bool)
    for z in range(-int(half)-1,int(half)+2):
        k=np.flatnonzero(use&on&(lev==z))
        if not len(k): continue
        g=np.c_[gx.ravel()+lo[0],gy.ravel()+lo[1],np.full(gx.size,float(z))]
        d=tree.query(g,distance_upper_bound=5)[0].reshape(gx.shape)
        for r,rb in enumerate(RB):
            lab,_=ndimage.label(d>=rb)
            out=lab==lab[0,0]
            far=ndimage.distance_transform_edt(~out)
            ins[r,k]=far[ij[k,0],ij[k,1]]>rb+1
    tot=np.maximum(np.bincount(who[use],minlength=nl),1)
    return np.array([np.bincount(who[use],weights=i[use],minlength=nl)/tot for i in ins]).T
def classes(pxyz,who,lxyz,nl):
    tp,tl=cKDTree(pxyz),cKDTree(lxyz)
    touch=np.zeros(nl,bool); np.logical_or.at(touch,who,tp.query_ball_point(lxyz,4.0,return_length=True)>0)
    pr=tl.query_pairs(4.0,output_type='ndarray'); a,b=who[pr[:,0]],who[pr[:,1]]; k=a!=b; a,b=a[k],b[k]
    sh=np.zeros(nl,bool); sh[a[~touch[b]]]=True; sh[b[~touch[a]]]=True
    nb=tp.query_ball_point(lxyz,10.0,return_length=True); enc=np.zeros(nl)
    for i in np.flatnonzero(touch):
        q=np.flatnonzero(who==i); j=q[np.argmax(nb[q])]; o=(who[tl.query_ball_point(lxyz[j],10.0)]!=i).sum()
        enc[i]=nb[j]/max(nb[j]+o,1)
    return touch,touch&~sh,enc
