import json,glob,os,sys,gzip,base64
import numpy as np
sys.path.insert(0,os.path.abspath('.github/memprotmd'))
import memplug as M, lumen
for d in sorted(glob.glob('dl/*/build-*')):
    i=d.split('build-')[1][:4]; tag=i+('F' if d.split('/')[1]=='two' else '')
    rep=json.load(open(d+'/lumenfill.json')) if os.path.exists(d+'/lumenfill.json') else None
    rj=lambda n:json.load(open(d+'/'+n)) if os.path.exists(d+'/'+n) else {}
    print('RR L|',tag,'outcome',rj('result.json').get('outcome'),'grompp',{k:v.get('ok') for k,v in rj('grompp.json').items()} if rj('grompp.json') else None,'pose',rj('posecheck.json').get('ok'))
    print('RR L|',tag,'FILL',json.dumps(rep))
    f=[p for p in glob.glob(d+'/%s.pdb'%i)]
    if not f: print('RR L|',tag,'no pdb'); continue
    ls=[l.rstrip('\n') for l in open(f[0],errors='replace') if l[:6] in('ATOM  ','HETATM')]
    prot,named,lip,h,up=M.read('\n'.join(ls))
    W=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in ls if l[12:16].strip() in('OW','OH2')])
    for mid,half in M.bilayers(h,up,i in('38ki','5era','8xh8','8xgf','7zxm')):
        z=lambda x:(x[0],x[1],x[2]-mid)
        for v in lumen.judge([(r,[(a,z(x)) for a,x in q]) for r,q in prot],[(n,p,a,z(x)) for n,p,a,x in lip],half,named)[0]:
            if v['is']=='narrow': continue
            n=int(((np.hypot(W[:,0]-v['at'][0],W[:,1]-v['at'][1])<max(v['r'],3)+1)&(abs(W[:,2]-mid)<9)).sum())
            print('RR L|',tag,'FINAL',v['is'],'r %.1f'%v['r'],'at',np.round(v['at'],1).tolist(),'mid %.1f half %.1f'%(mid,half),'lipids',v['lipids'],'waters18',n)
    import collections
    print('RR L|',tag,'files',sorted(os.listdir(d))[:60])
    for n in ('result.json','posecheck.json','crosscheck.json'):
        if os.path.exists(d+'/'+n): print('RR L|',n,json.dumps(rj(n))[:1200])
    o=[l[12:54] for l in ls if l[12:16].strip() in('CA','P','P8')]
    s_=base64.b64encode(gzip.compress('\n'.join(o).encode(),9)).decode()
    for k in range(0,len(s_),20000): print('RR D|%s|%d|%s'%(tag,k,s_[k:k+20000]))
