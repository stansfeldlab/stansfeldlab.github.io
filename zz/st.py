import subprocess,os,glob,json,sys
sys.path[:0]=['zz']
for run,ids in (('52180719663','6y47 3por 2y0h 2y0l 7tt6 8us2 9fy9 9fwb 9fwz 9p1u'),('52186107632','1bh3 9i93 2ynk')):
    subprocess.run(['gh','run','download',run,'-R',os.environ['GITHUB_REPOSITORY'],'-n','systems','-D','s/'+run],check=True)
    subprocess.run([sys.executable,'-I','tools/memprotmd-systems/select_entries.py','s','sel.json','--core'])
    for i in ids.split():
        e='s/%s/out/pdb/pdb_0000%s/'%(run,i)
        try:
            m=json.load(open(e+'ccd2md/physiological/metadata.json')); b=m['build']['ccd2md']
            sys.path.insert(0,'tools/memprotmd-systems'); import boxcheck
            from pathlib import Path
            print('RR',i,m['status'],'side',(b.get('orientation_check') or {}).get('ok'),'kin',(b.get('kin_check') or {}).get('ok'),'pose',(b.get('pose_check') or {}).get('ok'),'dep',b.get('ca_rmsd_to_deposited'),'gap',boxcheck.image_gap(Path(e+'ccd2md/physiological/structure.pdb')),flush=True)
        except Exception as x: print('RR',i,repr(x)[:150])
print('RR held',open('held.tsv').read() if os.path.exists('held.tsv') else '')
