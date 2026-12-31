import { chromium } from 'playwright-core'; import fs from 'node:fs';
const b = await chromium.launch({channel:'chrome',args:['--use-angle=swiftshader','--enable-unsafe-swiftshader']});
const out=(n,p)=>{const t=fs.readFileSync(p).toString('base64');for(let k=0;k*20000<t.length;k++)console.log(`D|${n}|${k}|${t.slice(k*20000,(k+1)*20000)}`)};
const S='http://localhost:8765/memprotmd/#/';
for (const id of ['3m9i','8sjy','1sor','8sjx','8c9h','2zw3','8zar']) { const p=await b.newPage({viewport:{width:1100,height:900}}); p.on('pageerror',e=>console.log('ERR',id,e.message));
  await p.goto(S+'ref/PDB/pdb_0000'+id); await p.waitForTimeout(9000); console.log('RR',id,await p.evaluate(()=>[...document.querySelectorAll('img.heroimg')].map(e=>e.src.split('/').pop()+':'+e.naturalWidth).join(' ')+' | '+[...document.querySelectorAll('.chainpick a')].map(a=>a.innerText.replace(/\s+/g,' ')).join('; ').slice(0,200)));
  await (await p.$('#mol-host')).screenshot({path:'t.jpg',type:'jpeg',quality:70}); out(id+'-pic','t.jpg');
  await p.click('#mol-open'); await p.waitForTimeout(id==='21jt'?70000:40000); await (await p.$('#mol-host')).screenshot({path:'t.jpg',type:'jpeg',quality:70}); out(id+'-3d','t.jpg'); await p.close(); }
await b.close();
