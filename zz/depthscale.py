import json,numpy as np,pyarrow.parquet as pq,collections
f=pq.ParquetFile('r.parquet'); print('RR cols',f.schema_arrow.names,'rows',f.metadata.num_rows,'groups',f.num_row_groups)
A=json.load(open('zz/acc.json')); bad=set(A['bad']); acc=A['acc']
names=f.schema_arrow.names; idc=[c for c in names if c.lower() in('entry','pdb','pdb_id','id','storage')][0]
AL={'HSD':'HIS','HSE':'HIS','HSP':'HIS','HID':'HIS','HIE':'HIS','HIP':'HIS','CYX':'CYS','MSE':'MET'}
AAS='ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(); ix={a:i for i,a in enumerate(AAS)}
NB=16; W=2.5
import pandas as pd
tot=collections.defaultdict(lambda:np.zeros((3,20,NB))); used=set(); low={c.lower():c for c in names}
want=[idc,'resName','z','leaflet_upper','leaflet_lower',low['tail'],low['solvent']]
for b in f.iter_batches(batch_size=400000,columns=want):
    d=b.to_pandas(); d.columns=['id','aa','z','u','l','t','s']; d['id']=d.id.astype(str).str[-4:].str.lower()
    d=d[~d.id.isin(bad)].dropna(); d['aa']=d.aa.replace(AL).map(ix); d=d.dropna(); hf=(d.u-d.l).abs()/2; d=d[hf>7]; hf=hf[hf>7]
    x=((d.z-(d.u+d.l)/2)/hf*17.8).abs().values; k=(x/W).astype(int); m=k<NB; d=d[m];k=k[m]
    for i,g in d.assign(k=k).groupby('id'):
        a=tot[i]; q=(g.aa.values.astype(int),g.k.values); np.add.at(a[0],q,1); np.add.at(a[1],q,g.t.values); np.add.at(a[2],q,g.s.values); used.add(i)
P=collections.defaultdict(list)
for i,a in tot.items(): P[acc.get(i,i)].append(a)
S=np.zeros((2,20,NB));N=np.zeros((20,NB));C=np.zeros((20,NB))
for v in P.values():
    n=sum(a[0] for a in v); 
    with np.errstate(all='ignore'):
        t=sum(np.where(a[0]>0,a[1]/np.maximum(a[0],1),0) for a in v)/np.maximum(sum(a[0]>0 for a in v),1); s=sum(np.where(a[0]>0,a[2]/np.maximum(a[0],1),0) for a in v)/np.maximum(sum(a[0]>0 for a in v),1)
    ok=n>0; S[0]+=np.where(ok,t,0);S[1]+=np.where(ok,s,0);N+=ok;C+=n
T=S[0]/N;O=S[1]/N
print('RR entries',len(used),'proteins',len(P)); print('RR JSON',json.dumps(dict(aa=AAS,w=W,tail=T.round(5).tolist(),solv=O.round(5).tolist(),n=N.astype(int).tolist(),c=C.astype(int).tolist())))
