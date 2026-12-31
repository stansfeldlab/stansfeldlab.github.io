import { chromium } from 'playwright-core';
import { prepare, sceneFor } from './scene.mjs';
import { hidePolymerGaps } from '../../memprotmd/molstar-gaps.mjs';
import { secondary } from '../../memprotmd/dssp.mjs';
import fs from 'node:fs/promises';

// Use the simulation folder's exact basename before "_default_dppc"; or s3:<entry ID> for an entry with no MemProtMD
// simulation yet (a baseline entry), drawn from its CCD2MD DPPC system in the memprotmd-data bucket; or ccd2md:<entry ID>,
// the same picture under a name of its own, for an entry shown by its CCD2MD system whether simulated or not.
const arg = process.argv[2] ?? '';
const own = arg.startsWith('ccd2md:');
const fromS3 = own || arg.startsWith('s3:');
const storageId = fromS3 ? arg.slice(arg.indexOf(':') + 1) : arg;
if (fromS3 ? !/^pdb_[a-z0-9]{8}$/.test(storageId) : !/^(?:[a-z0-9]{4}|pdb_[a-z0-9]{8})$/.test(storageId)) {
  throw Error('Expected a lowercase Oxford storage ID, e.g. 7aky or pdb_00007aky, or s3:pdb_00007aky');
}
const base = 'https://memprotmd.bioch.ox.ac.uk/data/memprotmd/simulations/';
const s3Base = `https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/${storageId}/ccd2md/dppc/`;
async function fetchSnapshot(url) {
  for (let attempt = 1; ; attempt++) {
    let response;
    try {
      response = await fetch(url, { signal: AbortSignal.timeout(120000) });
      if (response.ok) return await response.text();
      throw Error(`Structure download failed: ${response.status}`);
    } catch (error) {
      if (attempt >= 3 || (response && !response.ok && response.status < 500 && response.status !== 429)) throw error;
      console.warn(`Retrying the structure download after attempt ${attempt}: ${error.message}`);
      await new Promise(resolve => setTimeout(resolve, 2000 * attempt));
    }
  }
}
let names;
let source;
if (fromS3) {
  // the dataset must be validated, and its viewer file is the protein and bilayer as built (atomistic, CG2AT)
  const meta = JSON.parse(await fetchSnapshot(`${s3Base}metadata.json`));
  if (meta.status !== 'validated' || !meta.viewer?.path) throw Error(`ccd2md/dppc is ${meta.status}, or has no viewer file`);
  source = await fetchSnapshot(s3Base + meta.viewer.path);
  names = meta.viewer.lipids ?? [];
} else {
  source = await fetchSnapshot(`${base}${storageId}_default_dppc/files/structures/web_vis.pdb`);
  const entryId = storageId.length === 4 ? 'pdb_0000' + storageId : storageId;
  const entry = await fetch(`https://raw.githubusercontent.com/stansfeldlab/stansfeldlab.github.io/main/memprotmd/data/entries/${entryId}.json`);
  if (!entry.ok && entry.status !== 404) throw Error(`Entry metadata failed: ${entry.status}`);
  const composition = entry.ok ? (await entry.json()).sim?.composition : {};
  names = Object.keys(composition ?? {});
}
// zz: keep only lipids in a slab through the middle, so a wide lumen reads as empty
if (process.env.SLAB) {
  const half = Number(process.env.SLAB);
  const ys = [];
  for (const l of source.split('\n')) if (l.startsWith('ATOM') || l.startsWith('HETATM')) ys.push(+l.substr(38, 8));
  const mid = ys.reduce((s, v) => s + v, 0) / ys.length;
  const AA3 = new Set('ALA ARG ASN ASP CYS GLN GLU GLY HIS HSD HSE HSP ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(' '));
  const keep = new Set();
  for (const l of source.split('\n')) {
    const k = l.slice(0, 6);
    if (k !== 'ATOM  ' && k !== 'HETATM') continue;
    if (AA3.has(l.substr(17, 3).trim())) continue;
    if (Math.abs(+l.substr(38, 8) - mid) < half) keep.add(l.substr(17, 10));
  }
  source = source.split('\n').filter((l) => {
    const k = l.slice(0, 6);
    if (k !== 'ATOM  ' && k !== 'HETATM') return true;
    if (AA3.has(l.substr(17, 3).trim())) return true;
    return keep.has(l.substr(17, 10));
  }).join('\n');
}
let { pdb, ss } = prepare(source, !fromS3);
if (!/^ATOM  /m.test(pdb)) throw Error('Snapshot has no protein atom records');
// no helix and strand records (a CCD2MD system): work them out from the coordinates, as the 3D view does
if (!ss.h.length && !ss.s.length) ss = secondary(pdb);
const scene = sceneFor('http://render.test/clean.pdb', ss, names.length ? names : ['DPPC'], false);
const imageSize = 1000;
const browser = await chromium.launch({channel:'chrome',args:['--use-angle=swiftshader','--enable-unsafe-swiftshader']});
try {
  const page = await browser.newPage({ viewport:{width:imageSize,height:imageSize} });
  await page.route('**/*', async route => {
    const u = route.request().url();
    if (u === 'http://render.test/') return route.fulfill({contentType:'text/html',body:`<style>*{margin:0} #viewer,canvas{width:${imageSize}px;height:${imageSize}px} #viewer{position:relative} </style><div id="viewer"></div>`});
    if (u.endsWith('/clean.pdb')) return route.fulfill({contentType:'text/plain',body:pdb});
    return route.abort();
  });
  await page.goto('http://render.test/');
  await page.addScriptTag({path:new URL('./molstar.js', import.meta.url).pathname});
  await page.addScriptTag({content: hidePolymerGaps.toString()});
  const image = await page.evaluate(async ({ scene, imageSize }) => {
    const v = await molstar.Viewer.create(document.querySelector('#viewer'),{layoutIsExpanded:false,layoutShowControls:false,viewportBackgroundColor:'#ffffff'});
    v.plugin.canvas3d.setProps({camera:{mode:'orthographic'}});
    await v.loadMvsData(JSON.stringify(scene),'mvsj');
    await hidePolymerGaps(v);
    const counts = v.plugin.managers.structure.hierarchy.current.structures[0]?.components.map(c=>c.cell.obj?.data.elementCount);
    if (!counts || counts.length !== 2 || counts.some(x=>!x)) throw Error('Missing protein or phosphates: '+counts);
    const shot = v.plugin.helpers.viewportScreenshot;
    shot.behaviors.values.next({...shot.values,format:{name:'jpeg',params:{quality:0.94}},resolution:{name:'custom',params:{width:imageSize,height:imageSize}},transparent:false,axes:{name:'off',params:{}}});
    await new Promise(r=>setTimeout(r,1000));
    const image = await shot.getImageDataUri();
    const dimensions = await new Promise((resolve, reject) => {
      const decoded = new Image();
      decoded.onload = () => resolve([decoded.naturalWidth, decoded.naturalHeight]);
      decoded.onerror = () => reject(new Error('Could not decode rendered JPEG'));
      decoded.src = image;
    });
    if (dimensions[0] !== imageSize || dimensions[1] !== imageSize) {
      throw Error(`Expected ${imageSize}x${imageSize} JPEG, got ${dimensions[0]}x${dimensions[1]}`);
    }
    return image;
  },{scene,imageSize});
  if (!image.startsWith('data:image/jpeg;base64,')) throw Error('Expected JPEG output');
  await fs.writeFile(`${storageId}${own ? '-ccd2md' : ''}-molstar.jpg`, Buffer.from(image.split(',')[1], 'base64'));
} finally { await browser.close(); }
