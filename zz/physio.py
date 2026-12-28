import os,json,subprocess,glob
R=os.environ['GITHUB_REPOSITORY']; r='52397890399'
subprocess.run(['gh','run','download',r,'-R',R,'-n','systems','-D','s'],check=True); subprocess.run(['gh','run','download',r,'-R',R,'-n','build-11xy-dppc','-D','b'],check=True)
subprocess.run(['gh','run','download','52396247536','-R',R,'-n','mempro-11xy','-D','m'],check=True)
for f in glob.glob('m/*/*')+glob.glob('m/8k5o/martinize/*'): print('RR scr',f,os.path.getsize(f))
print('RR cmd',open('b/command.txt').read().strip())
for l in open('b/trial.log'):
    if 'was not run' in l or 'Running martinize2' in l: print('RR log',l.strip())
e='s/out/pdb/pdb_000011xy/mempro/'; m=json.load(open(e+'metadata.json')); print('RR',m['status'],[(f['path'],f['bytes']) for f in m['files']])
print('RR',open('s/plan/11xy-assemble.json').read()[:700])
