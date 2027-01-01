import json,os,sys,math
import numpy as np
from scipy import ndimage
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,'.github/memprotmd')
import memplug as M, lumen as L, pore
GOT=[]
orig_lin=L.lining
def spy(cen,zs,xyz,owner,names):
    GOT.append((cen,zs,xyz,owner,names)); return orig_lin(cen,zs,xyz,owner,names)
L.lining=spy
R0=2.5
def onward(cen,zs,xyz,owner,names,el,sign):
    k=max(cen) if sign>0 else min(cen); x,y,_=cen[k]; z=zs[k]; n=0; out=[]
    fine,pore.STEP=pore.STEP,1.0
    try:
        gx=np.arange(x-28,x+29,1.0); gy=np.arange(y-28,y+29,1.0); last=None; why='far'
        for s in range(1,47):
            h=z+sign*1.5*s
            near=xyz[(np.abs(xyz[:,2]-h)<10)&(np.abs(xyz[:,0]-x)<45)&(np.abs(xyz[:,1]-y)<45)]
            if len(near)<60: why='out'; break
            m=(np.abs(xyz[:,2]-h)<10)&(np.abs(xyz[:,0]-x)<45)&(np.abs(xyz[:,1]-y)<45)
            ins=pore.enclosed(near,gx,gy,h)
            if not ins.any(): why='out'; break
            w=np.argwhere(ins); r=np.full(ins.shape,-9.0); r[ins]=pore.clearance(np.c_[gx[w[:,0]],gy[w[:,1]],np.full(len(w),h)],xyz[m],el[m])
            lab,_=ndimage.label(r>=1.4)
            if last is None:
                i,j=np.argmin(abs(gx-x)),np.argmin(abs(gy-y)); seed=np.zeros(ins.shape,bool); seed[max(0,i-3):i+4,max(0,j-3):j+4]=True
            else: seed=last
            hit=set(np.unique(lab[seed]))-{0}
            if not hit:
                # shut by protein, or out from under it: is the ground ahead filled by atoms or open?
                free=pore.clearance(np.c_[np.repeat(gx,len(gy)),np.tile(gy,len(gx)),np.full(len(gx)*len(gy),h)],xyz[m],el[m]).reshape(ins.shape)
                why='out' if (free[seed]>=1.4).any() else 'shut'; break
            reg=np.isin(lab,list(hit)); last=reg; rr=np.where(reg,r,-9); a,b=np.unravel_index(rr.argmax(),rr.shape)
            c={0:(gx[a],gy[b],float(rr[a,b]))}
            wall,share=orig_lin(c,np.array([h]),xyz,owner,names); t=sum(share[0].values())
            out.append((round(float(rr[a,b]),1),round(sum(L.SCALE['single'][q]*v for q,v in share[0].items())/t,2) if t else None))
    finally: pore.STEP=fine
    return out,why
def one(a):
    p,src,ch=a
    try:
        GOT.clear(); tmp='/tmp/o_%s.json'%p
        r=M.work((p,src,tmp,(False,ch),M.cofactors('memprotmd',p),9e12,False))
        if r[1]!='made': return p,None
        keep=[]; f0=json.load(open(tmp)); res=[]
        for cen,zs,xyz,owner,names in GOT:
            s=L.score(cen,zs,orig_lin(cen,zs,xyz,owner,names)[1],20.0)
            if not s or s['r']<2.6: continue
            el=np.full(len(xyz),1.75)
            u=onward(cen,zs,xyz,owner,names,el,1); d=onward(cen,zs,xyz,owner,names,el,-1)
            res.append({'r':round(s['r'],2),'core':round(s['core'],2),'x':round(float(np.mean([v[0] for v in cen.values()])),1),'up':u[0],'down':d[0],'ends':[u[1],d[1]]})
        return p,{'lum':f0['lumens'],'ext':res}
    except Exception as e: return p,{'err':'%s %s'%(type(e).__name__,str(e)[:80])}
if __name__=='__main__':
    n=int(sys.argv[1]); ids=open('zz/extids.txt').read().split()[n::6]
    data=json.load(open('memprotmd/data/index.json')); pend=set(data['pending']); dbl=set(json.load(open('memprotmd/data/snapshot/filters.json')).get('shape',{}).get('double') or [])
    with ProcessPoolExecutor(4) as ex:
        for p,r in ex.map(one,[(p,'ccd2md' if p in pend or p in dbl else 'sim',False) for p in ids]):
            if r and 'lum' in r:
                for q in r['lum']:
                    for v in q: v.pop('ways',None)
            print('RR X|%s|%s'%(p[-4:],json.dumps(r,separators=(',',':'))),flush=True)
