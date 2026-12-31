"""Trial: take lipid out of a pore, or put lipid in an empty plug, of a finished CCD2MD system. python refill.py 5era"""
import gzip,json,os,re,subprocess,sys,urllib.request,base64
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,os.path.abspath('.github/memprotmd'))
import memplug as M, lumen
me=sys.argv[1]; B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000%s/ccd2md/dppc/'%me
def get(u):
    r=urllib.request.urlopen(u,timeout=120).read(); return gzip.decompress(r) if r[:2]==b'\x1f\x8b' else r
def say(*a): print('RR L|',*a,flush=True)
meta=json.loads(get(B+'metadata.json')); os.makedirs('w',exist_ok=True)
FF=[]
def files(o,pre=''):
    if isinstance(o,dict):
        if str(o.get('path','')).endswith('.ff/') : FF.append(o)
        for v in o.values(): files(v)
    elif isinstance(o,list):
        for v in o: files(v)
files(meta); print(json.dumps(FF)[:1500])
for f in meta['files']:
    p=f['path']
    if p.startswith(('topology/','parameters/')) or p=='structure.pdb':
        open('w/'+os.path.basename(p),'wb').write(get(B+p))
for ff in FF:
    os.makedirs('w/charmm36-ccd2md.ff',exist_ok=True)
    base=ff.get('url') or ff.get('source') or ''
    for x in ff.get('files',[]):
        n=x['path'];
        for u in [x.get('url'),base+n if base.startswith('http') else None,'https://memprotmd-data.s3.eu-north-1.amazonaws.com/'+str(ff.get('shared',''))+n,B+'topology/charmm36-ccd2md.ff/'+n]:
            if not u: continue
            try: open('w/charmm36-ccd2md.ff/'+n,'wb').write(get(u)); break
            except Exception as e: err=(u,str(e))
        else: say('missing',err)
os.chdir('w')
L=[l for l in open('structure.pdb').read().splitlines()]
box=next(l for l in L if l.startswith('CRYST1')); at=[l for l in L if l[:6] in('ATOM  ','HETATM')]
def xyz(ls): return np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in ls])
mol=[]; last=None
for i,l in enumerate(at):
    k=(l[17:21].strip(),l[22:27]); 
    if k!=last or l[12:16].strip()=='OW': mol.append([k[0],[]])
    mol[-1][1].append(l); last=k
kinds=[m[0] for m in mol]; ip=[i for i,k in enumerate(kinds) if k=='DPPC']; iw=[i for i,k in enumerate(kinds) if k=='SOL']
say('molecules',len(ip),'DPPC',len(iw),'water',sorted(set(kinds)-set(lumen.SCALE['single']))[:12])
prote=[l for i,m in enumerate(mol[:ip[0]]) for l in m[1]]; lipid=[mol[i][1] for i in ip]; water=[mol[i][1] for i in iw]; ions=[l for m in mol[iw[-1]+1:] for l in m[1]]
def write(name,groups):
    n=0; r=0
    with open(name,'w') as f:
        f.write('TITLE x\n'+box+'\nMODEL        1\n')
        for g in groups:
            for m in g:
                r+=1
                for l in m:
                    n+=1; keep=l[22:26] if g is groups[0] else '%4d'%(r%10000)
                    f.write('ATOM  %5d%s%s%s\n'%(n%100000,l[11:22],keep,l[26:]))
        f.write('TER\nENDMDL\n')
def top(nl,nw):
    s=open('topol.top').read(); s=re.sub(r'(?m)^DPPC\s+\d+','DPPC %d'%nl,s); s=re.sub(r'(?m)^TIP3P\s+\d+','TIP3P %d'%nw,s); open('new.top','w').write(s)
def judge(ls):
    prot,named,lip,h,up=M.read('\n'.join(ls)); out=[]
    for mid,half in M.bilayers(h,up,me=='5era'):
        z=lambda x:(x[0],x[1],x[2]-mid)
        out.append((mid,half)+lumen.judge([(r,[(a,z(x)) for a,x in q]) for r,q in prot],[(n,p,a,z(x)) for n,p,a,x in lip],half,named))
    return out
def tell(tag,ls):
    J=judge(ls); W=xyz([l for l in ls if l[17:21].strip()=='SOL' and l[12:16].strip()=='OW'])
    for mid,half,f,held,fill in J:
        for v in f:
            if v['is']=='narrow': continue
            on=(np.hypot(W[:,0]-v['at'][0],W[:,1]-v['at'][1])<max(v['r'],3)+1)&(abs(W[:,2]-mid)<9)
            say(tag,v['is'],'r %.1f'%v['r'],'lipids',v['lipids'],'waters in the middle 18 A',int(on.sum()),'mid %.1f half %.1f at'%(mid,half),np.round(v['at'],1).tolist())
    return J
J=tell('before',at)
PH=[l for l in prote if l[12:16].strip().lstrip('0123456789')[:1]!='H']; P=xyz(PH)
heavy=lambda m:[l for l in m if l[12:16].strip().lstrip('0123456789')[:1]!='H']
rng=np.random.default_rng(1)
if any(f['is']=='pore' and f['lipids'] for *_,F,_,_ in J for f in F) and me=='5era':
    drop=set().union(*[h for _,_,_,h,_ in J]); say('take out',len(drop),'lipids')
    gone=np.concatenate([xyz(lipid[i]) for i in drop]); lipid=[m for i,m in enumerate(lipid) if i not in drop]
    write('dry.pdb',[[prote],lipid,water,[ions]]); 
    subprocess.run('gmx -quiet solvate -cp dry.pdb -cs spc216.gro -o wet.pdb',shell=True,check=True)
    a=[l for l in open('wet.pdb',errors='replace') if l[:4]=='ATOM' or l[:6]=='HETATM'][len(prote)+sum(map(len,lipid))+sum(map(len,water))+len(ions):]
    new=[a[i:i+3] for i in range(0,len(a),3)]; o=xyz([m[0] for m in new]); near=cKDTree(gone).query(o)[0]<2.5
    tmpl=water[0]; add=[[t[:30]+l[30:54]+t[54:].rstrip('\n') for t,l in zip(tmpl,m)] for m,k in zip(new,near) if k]
    say('offered',len(new),'waters, kept',len(add)); water=water+add
else:
    mid,half,F,held,fill=J[0]; v=max((f for f in F if f['is']=='plug' and not f['lipids']),key=lambda f:f['r'])
    fill=np.array(fill); fill=fill[np.hypot(fill[:,0]-v['at'][0],fill[:,1]-v['at'][1])<25]; c=np.array(v['at'])
    hs=np.unique(fill[:,2]); 
    n=max(1,round(np.pi*v['r']**2/62)); say('put in',n,'a leaflet: room %.0f A2'%(np.pi*v['r']**2))
    Pn=xyz([l for m in lipid for l in m if l[12:16].strip()=='P'])[:,2]; put=[]; block=P
    for side in (1,-1):
        pool=[i for i,m in enumerate(lipid) if (Pn[i]-mid)*side>0]; pz=np.median(Pn[pool])
        for _ in range(n):
            tree=cKDTree(block); best=(1e9,)
            for i in pool:
                m=heavy(lipid[i]); X=xyz(m); tl=[k for k,l in enumerate(m) if re.fullmatch(r'C[23]\d+',l[12:16].strip()) and int(l[12:16].strip()[2:])>=3]
                X=X-np.r_[X[tl][:,:2].mean(0),0]; X[:,2]+=pz-X[[k for k,l in enumerate(m) if l[12:16].strip()=='P'][0],2]
                # straightest tails first
                if X[tl][:,:2].std(0).max()>4.5: continue
                for t in np.arange(0,2*np.pi,np.pi/12):
                    R=np.array([[np.cos(t),-np.sin(t),0],[np.sin(t),np.cos(t),0],[0,0,1]]); Y=X@R.T
                    for dx in (-1.5,0,1.5):
                        for dy in (-1.5,0,1.5):
                            for dz in (-3,0,3):
                                q=Y+[c[0]+dx,c[1]+dy,dz]; d=tree.query(q,distance_upper_bound=3.6)[0]; d=np.where(np.isfinite(d),d,3.6); s=((3.6-d)**2).sum()+0.05*abs(dz)
                                if s<best[0]: best=(s,i,t,(dx,dy,dz),d.min(),(d<2).sum())
            s,i,t,sh,dm,bad=best; say('best score %.1f, closest %.2f A, atoms under 2 A: %d, shift %s'%(s,dm,bad,sh))
            m=lipid[i]; X=xyz(m); h=[k for k,l in enumerate(m)]; tl=[k for k,l in enumerate(m) if re.fullmatch(r'C[23]\d+',l[12:16].strip()) and int(l[12:16].strip()[2:])>=3]
            p=[k for k,l in enumerate(m) if l[12:16].strip()=='P'][0]; X=X-np.r_[X[tl][:,:2].mean(0),0]; X[:,2]+=pz-X[p,2]
            R=np.array([[np.cos(t),-np.sin(t),0],[np.sin(t),np.cos(t),0],[0,0,1]]); X=X@R.T+[c[0]+sh[0],c[1]+sh[1],sh[2]]
            put.append([l[:30]+'%8.3f%8.3f%8.3f'%tuple(x)+l[54:] for l,x in zip(m,X)]); block=np.concatenate([block,X])
    lipid=lipid+put; pt=cKDTree(np.concatenate([xyz(m) for m in put])); o=xyz([m[0] for m in water])
    bad=(pt.query(o)[0]<2.6)|((np.hypot(o[:,0]-c[0],o[:,1]-c[1])<v['r']+2)&(abs(o[:,2]-mid)<10)); say('waters taken out',int(bad.sum()))
    water=[m for m,b in zip(water,bad) if not b]
write('new.pdb',[[prote],lipid,water,[ions]]); top(len(lipid),len(water))
run=lambda c:subprocess.run(c,shell=True,capture_output=True,text=True)
def gmx(mdp,inp,name):
    r=run('gmx -quiet grompp -f %s -c %s -r %s -p new.top -o %s.tpr -maxwarn 5'%(mdp,inp,inp,name))
    if r.returncode: say('grompp failed',r.stderr[-1500:].replace('\n',' / ')); sys.exit(0)
    r=run('gmx -quiet mdrun -deffnm %s -nt 4 -c %s.pdb'%(name,name)); say(name,'exit',r.returncode, r.stderr[-600:].replace('\n',' / ')); 
    if r.returncode: sys.exit(0)
gmx('em.mdp','new.pdb','em')
s=open('10ns-pr-membrane.mdp').read()
ns=int(sys.argv[2]); s=re.sub(r'(?m)^nsteps.*','nsteps = %d'%ns,s); s=re.sub(r'(?m)^nstlog.*','nstlog = 1000',s); s=re.sub(r'(?m)^nstenergy.*','nstenergy = 500',s)
if 'dt ' in s and True: open('soft.mdp','w').write(re.sub(r'(?m)^nsteps.*','nsteps = 2000',re.sub(r'(?m)^dt .*','dt = 0.0005',s)))
open('pr.mdp','w').write(re.sub(r'(?m)^gen_vel.*','gen_vel = yes',s))
gmx('soft.mdp','em.pdb','soft'); gmx('pr.mdp','soft.pdb','pr')
run('gmx -quiet trjconv -h'); 
subprocess.run('echo 0 | gmx -quiet trjconv -f pr.pdb -s pr.tpr -pbc mol -o whole.pdb',shell=True)
end=[l.rstrip('\n') for l in open('whole.pdb',errors='replace') if l[:6] in('ATOM  ','HETATM')]
tell('after',end)
# any tail threaded through an aromatic or proline ring
rings={'PHE':'CG CD1 CE1 CZ CE2 CD2','TYR':'CG CD1 CE1 CZ CE2 CD2','TRP':'CD2 CE2 CZ2 CH2 CZ3 CE3','PRO':'N CA CB CG CD','HSD':'CG ND1 CE1 NE2 CD2'}
R=[]; cur=None; atm={}
for l in end+['X'*80]:
    k=l[17:27]
    if k!=cur:
        r=(cur or '')[:3]
        if r in rings and all(a in atm for a in rings[r].split()): R.append(np.array([atm[a] for a in rings[r].split()]))
        atm={}; cur=k
    if l[:1]!='X': atm[l[12:16].strip()]=[float(l[30:38]),float(l[38:46]),float(l[46:54])]
LP=[l for l in end if l[17:21].strip()=='DPPC' and l[12:16].strip()[0] in 'COPN']; X=xyz(LP); T=cKDTree(X); hit=0
for g in R:
    c=g.mean(0); u=np.linalg.svd(g-c)[2][2]; near=T.query_ball_point(c,2.5)
    for a in near:
        for b in T.query_ball_point(X[a],1.7):
            if b>a or b not in near:
                sa,sb=(X[a]-c)@u,(X[b]-c)@u
                if sa*sb<0:
                    p=X[a]+(X[b]-X[a])*sa/(sa-sb)
                    if np.linalg.norm(p-c)<1.1: hit+=1
say('rings threaded by a lipid',hit)
for tag,ls in (('A',at),('B',end)):
    o=[l for l in ls if l[17:21].strip()!='SOL' and l[12:16].strip()[0]!='H' and l[12:16].strip().lstrip('0123456789')[:1]!='H' or l[12:16].strip()=='OW']
    s=base64.b64encode(gzip.compress(('\n'.join(l[12:54] for l in o)).encode(),9)).decode()
    for i in range(0,len(s),20000): print('RR D|%s|%s|%d|%s'%(me,tag,i,s[i:i+20000]))
