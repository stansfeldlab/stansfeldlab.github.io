import subprocess,os
subprocess.run(['gh','run','download','52405433848','-R',os.environ['GITHUB_REPOSITORY'],'-n','systems','-D','runs/r'])
subprocess.run(['python3','tools/memprotmd-systems/select_entries.py','runs','sel.json','--core'],stdout=subprocess.DEVNULL)
print('RR',open('sel.json').read().replace('\n','')); print('RR',open('held.tsv').read().replace('\n',' / '))
