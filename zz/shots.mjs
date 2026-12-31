import { chromium } from 'playwright-core'; import fs from 'node:fs';
const b = await chromium.launch({channel:'chrome',args:['--use-angle=swiftshader','--enable-unsafe-swiftshader']});
const out=(n,p)=>{const t=fs.readFileSync(p).toString('base64');for(let k=0;k*20000<t.length;k++)console.log(`D|${n}|${k}|${t.slice(k*20000,(k+1)*20000)}`)};
for (const f of fs.readdirSync('.').filter(f=>f.endsWith('-molstar.jpg'))) {
  const q=await b.newPage({viewport:{width:500,height:500}}); await q.setContent(`<style>*{margin:0}</style><img width=500 src="data:image/jpeg;base64,${fs.readFileSync(f).toString('base64')}">`); await q.waitForTimeout(500); await q.screenshot({path:'t.jpg',type:'jpeg',quality:75}); out(f.slice(8,12),'t.jpg'); await q.close(); }
for (const id of ['2zw3','1sor','8zar','9j3d','9j3e']) { const p=await b.newPage({viewport:{width:1100,height:900}}); p.on('pageerror',e=>console.log('ERR',id,e.message));
  await p.route('**/*-ccd2md-molstar.jpg', r=>{const f=r.request().url().split('/').pop(); return fs.existsSync(f)?r.fulfill({path:f}):r.abort();});
  await p.goto(`http://localhost:8765/memprotmd/#/ref/PDB/pdb_0000${id}`); await p.waitForTimeout(8000); console.log('SRC',id,await p.evaluate(()=>[...document.querySelectorAll('img.heroimg')].map(e=>e.src.split('/').pop()).join(' ')));
  await p.click('#mol-open'); await p.waitForTimeout(45000); await (await p.$('#mol-host')).screenshot({path:'t.jpg',type:'jpeg',quality:70}); out('page-'+id,'t.jpg'); console.log('NOTE',id,await p.evaluate(()=>document.querySelector('#mol-ctrl')?.innerText.replace(/\s+/g,' ').slice(0,600))); await p.close(); }
await b.close();
