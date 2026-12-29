import glob,os,sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,'tools/memprotmd-systems')
from saved_pose import fetch,BUCKET
ids=sorted(os.path.basename(f)[:-5] for f in glob.glob('memprotmd/data/snapshot/pdb_*.json'))
def one(i):
    try: return 'M|'+i[-4:]+'|'+' ; '.join(l.strip() for l in fetch(BUCKET+i+'/memprod/analysis/Energy.txt').decode().split('\n') if l.strip())
    except Exception as e: return 'X|%s|%s'%(i[-4:],str(e)[:60])
with ThreadPoolExecutor(12) as ex:
    for l in ex.map(one,ids): print(l,flush=True)
