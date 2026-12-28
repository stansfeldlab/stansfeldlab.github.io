import base64,sys,subprocess
from playwright.sync_api import sync_playwright
def out(pg,n):
    s=base64.b64encode(pg.locator('#mol-host').screenshot(type='jpeg',quality=55,timeout=240000)).decode(); print()
    for i in range(0,len(s),8000): print('D|%s|%d|%s'%(n,i//8000,s[i:i+8000]))
def ready(pg):
    pg.wait_for_function("()=>{const s=document.querySelector('#mol-host .mol-status');return !s||s.hidden||s.offsetParent===null}",timeout=400000); pg.wait_for_timeout(6000)
i,port,want=sys.argv[1],sys.argv[2],sys.argv[3].split(',')
with sync_playwright() as p:
    b=p.chromium.launch(channel='chrome',args=['--use-angle=swiftshader','--enable-unsafe-swiftshader'])
    pg=b.new_page(viewport=dict(width=760,height=900)); er=[]; pg.on('pageerror',lambda e:er.append(str(e)[:200])); pg.on('console',lambda m:er.append(m.text[:200]) if m.type=='error' else None)
    pg.set_default_timeout(120000)
    pg.goto(f'http://localhost:{port}/memprotmd/#/ref/PDB/pdb_0000{i}'); pg.wait_for_selector('#mol-open'); pg.click('#mol-open')
    ready(pg); out(pg,f'{i}-{port}-ss'); print('RR',i,port,pg.locator('#mol-note').inner_text()[:160],'errors',er[:4])
    print('RR buttons',pg.locator('.molrow button').all_inner_texts())
    for t in want:
        if not t: continue
        try:
            pg.get_by_role('button',name=t,exact=True).first.click(timeout=20000); pg.wait_for_timeout(3000); ready(pg); pg.wait_for_timeout(15000); out(pg,f'{i}-{port}-{t}'); print('RR',i,t,pg.locator('#mol-note').inner_text()[:160],er[:4])
        except Exception as e: print('RR',i,t,'FAIL',str(e)[:150])
