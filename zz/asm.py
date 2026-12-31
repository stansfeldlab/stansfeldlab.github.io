import gemmi,urllib.request,gzip,sys,numpy as np,collections
from scipy.spatial import cKDTree
for pid in sys.argv[1:]:
    t=gzip.decompress(urllib.request.urlopen('https://files.rcsb.org/download/%s.cif.gz'%pid,timeout=120).read()).decode()
    b=gemmi.cif.read_string(t).sole_block(); st=gemmi.make_structure_from_block(b); st.setup_entities()
    print('RR',pid,b.find_value('_struct.title')[:100]); 
    for r in b.find('_pdbx_struct_assembly.',['id','details','oligomeric_details','oligomeric_count']): print('RR  asm',list(r))
    for r in b.find('_pdbx_struct_assembly_gen.',['assembly_id','oper_expression','asym_id_list']): print('RR  gen',[x[:120] for x in r])
    print('RR  chains in file',len(st[0]))
    st.transform_to_assembly(st.assemblies[0].name,gemmi.HowToNameCopiedChain.Short)
    C=[]
    for ch in st[0]:
        p=[(r.name,r.seqid.num,[a.pos.tolist() for a in r if a.element.name!='H'],next((a.pos.tolist() for a in r if a.name=='CA'),None)) for r in ch.get_polymer()]
        ca=np.array([x[3] for x in p if x[3]]); 
        if len(ca)>10: C.append((ch.name,p,ca,np.array([a for x in p for a in x[2]])))
    print('RR  assembly chains',len(C),'residues',sum(len(c[2]) for c in C),'lengths',collections.Counter(len(c[2]) for c in C).most_common(6))
    allx=np.concatenate([c[3] for c in C]); own=np.concatenate([[i]*len(c[3]) for i,c in enumerate(C)]); T=cKDTree(allx); pr=T.query_pairs(1.6,output_type='ndarray'); m=pr[own[pr[:,0]]!=own[pr[:,1]]]
    cl=collections.Counter(tuple(sorted((C[own[i]][0],C[own[j]][0]))) for i,j in m); print('RR  atoms of different chains closer than 1.6 A:',len(m),cl.most_common(8))
    ident=[(C[i][0],C[j][0]) for i in range(len(C)) for j in range(i) if len(C[i][2])==len(C[j][2]) and np.linalg.norm(C[i][2]-C[j][2],axis=1).mean()<1.5]; print('RR  chains lying on one another',len(ident),ident[:6])
    lab=[]
    for i,c in enumerate(C):
        x=c[3]
        # side chains or backbones threading each other's rings show as CA-CA under 3
    ca=np.concatenate([c[2] for c in C]); o=np.concatenate([[i]*len(c[2]) for i,c in enumerate(C)]); q=cKDTree(ca).query_pairs(3.3,output_type='ndarray'); print('RR  CA of different chains under 3.3 A',int((o[q[:,0]]!=o[q[:,1]]).sum()),'| extent',np.ptp(ca,axis=0).round(0).tolist())
    ctr=[c[2].mean(0).round(0).tolist() for c in C][:26]; print('RR  centres',ctr)
