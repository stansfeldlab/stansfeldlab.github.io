import base64
from playwright.sync_api import sync_playwright
def out(pg,n):
    s=base64.b64encode(pg.screenshot(type='jpeg',quality=60)).decode(); print()
    for i in range(0,len(s),8000): print('D|%s|%d|%s'%(n,i//8000,s[i:i+8000]))
with sync_playwright() as p:
    b=p.chromium.launch(channel='chrome')
    for w in (390,1200):
        pg=b.new_page(viewport=dict(width=w,height=850)); pg.goto('http://localhost:8000/memprotmd/'); pg.wait_for_selector('.figures'); pg.wait_for_timeout(5000); pg.locator('.figures').scroll_into_view_if_needed(); out(pg,'home%d'%w); print('RR',pg.locator('.figures').inner_text().replace('\n',' '))
    pg.click('.figures a:nth-child(2)'); pg.wait_for_timeout(4000); print('RR',pg.url,pg.locator('#ts-msg').inner_text()); pg.goto('http://localhost:8000/memprotmd/#/status'); pg.wait_for_timeout(3000); print('RR status',pg.locator('[data-job]').count())
