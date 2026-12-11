import { chromium } from 'playwright-core';
import { prepare, sceneFor } from './scene.mjs';
import { hidePolymerGaps } from '../../memprotmd/molstar-gaps.mjs';
import fs from 'node:fs/promises';

// Use the simulation folder's exact basename before "_default_dppc".
const storageId = process.argv[2];
if (!/^(?:[a-z0-9]{4}|pdb_[a-z0-9]{8})$/.test(storageId ?? '')) {
  throw Error('Expected a lowercase Oxford storage ID, e.g. 7aky or pdb_00007aky');
}
const base = 'https://memprotmd.bioch.ox.ac.uk/data/memprotmd/simulations/';
const structure = await fetch(`${base}${storageId}_default_dppc/files/structures/web_vis.pdb`);
if (!structure.ok) throw Error(`Oxford structure download failed: ${structure.status}`);
const { pdb, ss } = prepare(await structure.text());
if (!/^ATOM  /m.test(pdb)) throw Error('Snapshot has no protein atom records');
const entryId = storageId.length === 4 ? 'pdb_0000' + storageId : storageId;
const entry = await fetch(`https://raw.githubusercontent.com/stansfeldlab/stansfeldlab.github.io/main/memprotmd/data/entries/${entryId}.json`);
if (!entry.ok && entry.status !== 404) throw Error(`Entry metadata failed: ${entry.status}`);
const composition = entry.ok ? (await entry.json()).sim?.composition : {};
const names = Object.keys(composition ?? {});
const scene = sceneFor('http://render.test/clean.pdb', ss, names.length ? names : ['DPPC'], false);
const browser = await chromium.launch({channel:'chrome',args:['--use-angle=swiftshader','--enable-unsafe-swiftshader']});
try {
  const page = await browser.newPage({ viewport:{width:1000,height:750} });
  await page.route('**/*', async route => {
    const u = route.request().url();
    if (u === 'http://render.test/') return route.fulfill({contentType:'text/html',body:'<style>*{margin:0} #viewer,canvas{width:1000px;height:750px} #viewer{position:relative} </style><div id="viewer"></div>'});
    if (u.endsWith('/clean.pdb')) return route.fulfill({contentType:'text/plain',body:pdb});
    return route.abort();
  });
  await page.goto('http://render.test/');
  await page.addScriptTag({path:new URL('./molstar.js', import.meta.url).pathname});
  await page.addScriptTag({content: hidePolymerGaps.toString()});
  const image = await page.evaluate(async scene => {
    const v = await molstar.Viewer.create(document.querySelector('#viewer'),{layoutIsExpanded:false,layoutShowControls:false,viewportBackgroundColor:'#ffffff'});
    v.plugin.canvas3d.setProps({camera:{mode:'orthographic'}});
    await v.loadMvsData(JSON.stringify(scene),'mvsj');
    await hidePolymerGaps(v);
    const counts = v.plugin.managers.structure.hierarchy.current.structures[0]?.components.map(c=>c.cell.obj?.data.elementCount);
    if (!counts || counts.length !== 2 || counts.some(x=>!x)) throw Error('Missing protein or phosphates: '+counts);
    const shot = v.plugin.helpers.viewportScreenshot;
    shot.behaviors.values.next({...shot.values,format:{name:'jpeg',params:{quality:0.94}},resolution:{name:'custom',params:{width:1000,height:750}},transparent:false,axes:{name:'off',params:{}}});
    await new Promise(r=>setTimeout(r,1000));
    return await shot.getImageDataUri();
  },scene);
  if (!image.startsWith('data:image/jpeg;base64,')) throw Error('Expected JPEG output');
  await fs.writeFile(`${storageId}-molstar.jpg`, Buffer.from(image.split(',')[1], 'base64'));
} finally { await browser.close(); }
