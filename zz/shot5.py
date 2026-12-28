
import base64,sys
from playwright.sync_api import sync_playwright
def out(pg,n):
    s=base64.b64encode(pg.locator('#mol-host').screenshot(type='jpeg',quality=60)).decode(); print()
    for i in range(0,len(s),8000): print('D|%s|%d|%s'%(n,i//8000,s[i:i+8000]))
with sync_playwright() as p:
    b=p.chromium.launch(args=['--use-gl=swiftshader','--enable-unsafe-swiftshader','--ignore-gpu-blocklist']); 
    for id in sys.argv[1:]:
        pg=b.new_page(viewport=dict(width=1000,height=900)); er=[]; pg.on('pageerror',lambda e:er.append(str(e)))
        pg.goto('http://localhost:8000/memprotmd/#/ref/PDB/pdb_0000'+id); pg.wait_for_selector('#mol-open',timeout=60000); pg.click('#mol-open')
        try:
            pg.wait_for_selector('[data-k="color"], .molrow',timeout=240000); pg.wait_for_timeout(60000)
        except Exception as e: print('RR',id,'wait',str(e)[:80])
        out(pg,id+'-0'); print('RR',id,pg.locator('#mol-note').inner_text(),'errors',er)
        for t in ('Subunit','Lipid'):
            q=pg.locator('.molrow button',has_text=t).first
            try: q.click(timeout=5000); pg.wait_for_timeout(45000); out(pg,id+'-'+t); print('RR',id,t,pg.locator('#mol-note').inner_text())
            except Exception as e: print('RR',id,t,str(e)[:100])
        pg.close()
