import sys,os,glob,subprocess,base64,io; sys.path.insert(0,'zz')
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import kincheck as K, sidecheck as S
from vecrd import rdp
import urllib.request,gzip
def fetch(i):
    d=urllib.request.urlopen(K.BUCKET%i,timeout=60).read(); open('b_%s.pdb'%i,'w').write((gzip.decompress(d) if d[:2]==b'\x1f\x8b' else d).decode('utf-8','replace')); return 'b_%s.pdb'%i
rows=[]
for a in sys.argv[1:]:
    run,l=a.split(':')
    for i in l.split(','):
        subprocess.run(['gh','run','download',run,'-R',os.environ['GITHUB_REPOSITORY'],'-n','build-%s-gram_negative_outer'%i,'-D','n/'+i],capture_output=True)
        f=glob.glob('n/%s/**/%s.pdb'%(i,i),recursive=True); rows.append((i,fetch(i),f[0] if f else None))
fig,ax=plt.subplots(len(rows),2,figsize=(9,3.9*len(rows)),squeeze=False)
for r,(i,b,n) in enumerate(rows):
    for c,p in enumerate((b,n)):
        q=ax[r,c]; q.set_aspect('equal'); q.axis('off')
        if not p: q.set_title(i.upper()+' after: no build'); continue
        s,x,k,h=rdp(p); m=(k.mean(0)+h.mean(0))/2
        # draw with the LPS leaflet up: the membrane's own normal
        u=np.linalg.svd(k-k.mean(0),full_matrices=False)[2][2]; u=u*np.sign((k.mean(0)-h.mean(0))@u); v=np.cross(u,[.3,1,.2]); v/=np.linalg.norm(v)
        q.scatter((k-m)@v,(k-m)@u,s=5,c='#d1495b'); q.scatter((h-m)@v,(h-m)@u,s=5,c='#e0a526')
        cut=[0]+[j+1 for j in range(len(x)-1) if np.linalg.norm(x[j+1]-x[j])>6]+[len(x)]; X=x-m
        for e,(a0,b0) in enumerate(zip(cut,cut[1:])): t=a0/len(x); q.plot(X[a0:b0]@v,X[a0:b0]@u,lw=.9,c=plt.cm.viridis(t*.9))
        q.set_title('%s %s'%(i.upper(),('published','rebuilt')[c]),fontsize=11)
        z=X@u; print('RR',i,('before','after')[c],'gap %.0f'%abs((k.mean(0)-h.mean(0))@u),'end %.0f bulk %d/%d'%(z[-1],(z>20).sum(),(z<-20).sum()),flush=True)
fig.tight_layout(); o=io.BytesIO(); fig.savefig(o,format='jpg',dpi=70,pil_kwargs={'quality':70}); s=base64.b64encode(o.getvalue()).decode(); print()
for j in range(0,len(s),8000): print('D|%d|%s'%(j//8000,s[j:j+8000]))
