import sys,glob,json
sys.path.insert(0,'tools/memprotmd-orientation'); import orient
sys.path.insert(0,'zz'); import sidedness
for f in sorted(glob.glob('zz/e/*.json')):
    i=f[-9:-5]
    try: r=orient.orient(f,i if i[0]!='9' else 'pdb_0000'+i); print('RR',i,r['flip'],r['source'],r['reason'][:130],r.get('uniprot',{}).get('counts'))
    except Exception as e: print('RR',i,'ERR',str(e)[:100])
