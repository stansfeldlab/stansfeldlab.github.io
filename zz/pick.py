import json,glob,re,sys
hits={}
for f in glob.glob('**/*.json',recursive=True):
    try: s=open(f,errors='ignore').read()
    except Exception: continue
    if 'c-ring' in s or 'rotor ring' in s: print(f,len(s),s[:300].replace('\n',' ')); i=s.find('c-ring'); print('   ',s[max(0,i-300):i+100].replace('\n',' '))
