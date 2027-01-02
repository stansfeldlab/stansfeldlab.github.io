import { chromium } from 'playwright-core';
import fs from 'fs';
const b=await chromium.launch({channel:'chrome',headless:true,args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader','--ignore-gpu-blocklist']});
const out=o=>console.log('RR '+JSON.stringify(o));
async function shot(el,n){const t=await el.screenshot({type:'png'});const s=t.toString('base64');for(let i=0,k=0;i<s.length;i+=6000,k++)console.log('IMG '+n+' '+k+' '+s.slice(i,i+6000));}
for(const [n,id] of [['a','pdb_000022wn']]){
  const p=await b.newPage({viewport:{width:1000,height:1500}}); const err=[];
  p.on('pageerror',e=>err.push(String(e).slice(0,160)));
  await p.goto('http://localhost:8765/memprotmd/index.html#/ref/PDB/'+id);
  try{
    await p.waitForSelector('#mol-open',{timeout:60000}); await p.click('#mol-open');
    await p.waitForSelector('#mol-ctrl .molbar',{timeout:90000}); await p.waitForTimeout(18000);
    const q=await p.$('#mol-ctrl [data-mol="pore"][data-i="1"]'); if(q){await q.click();await p.waitForTimeout(14000);}
    out([id,await p.$$eval('#mol-ctrl .molrow',r=>r.map(x=>x.querySelector('.eyebrow')?.textContent)),await p.$eval('#mol-note',x=>x.textContent).catch(()=>'')]);
    await shot(await p.$('#mol-host'),n);
    const t=await p.$eval('main',x=>x.innerText.replace(/\n+/g,' | ').slice(0,1200)).catch(()=>''); out([id,'text',t]);
  }catch(e){out([id,'FAIL',String(e).slice(0,250)]);}
  out([id,err]); await p.close();
}
await b.close();
