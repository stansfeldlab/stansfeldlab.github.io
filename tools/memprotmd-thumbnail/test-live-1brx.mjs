import { chromium } from 'playwright-core';

const browser = await chromium.launch({ channel: 'chrome', args: ['--use-angle=swiftshader', '--enable-unsafe-swiftshader'] });
try {
  const page = await browser.newPage({ viewport: { width: 1400, height: 900 } });
  page.on('pageerror', err => console.error('Page error:', err.message));
  await page.route('**/molstar.js', async route => {
    const response = await route.fetch();
    const source = await response.text();
    await route.fulfill({ response, body: source + `
      ;{
        const create = molstar.Viewer.create;
        molstar.Viewer.create = async function (...args) {
          const v = await create.apply(this, args);
          window.__testViewer = v;
          const load = v.loadMvsData;
          v.loadMvsData = async function (...args) {
            const result = await load.apply(this, args);
            window.__testBefore = v.plugin.managers.structure.hierarchy.current.structures.flatMap(s =>
              s.components.flatMap(c => c.representations.filter(r => r.cell.transform.params.type.name === 'cartoon')
                .map(r => r.cell.obj.data.repr.props.visuals.slice())));
            return result;
          };
          return v;
        };
      }
    ` });
  });
  await page.goto('https://stansfeldlab.github.io/memprotmd/#/ref/PDB/pdb_00001brx', { waitUntil: 'domcontentloaded', timeout: 120000 });
  await page.locator('#mol-open').click({ timeout: 120000 });
  await page.waitForFunction(() => {
    const viewer = window.__testViewer;
    const status = document.querySelector('#mol-host .mol-status');
    return viewer && window.__testBefore && status && status.hidden;
  }, null, { timeout: 180000 });
  const result = await page.evaluate(() => {
    const structures = window.__testViewer.plugin.managers.structure.hierarchy.current.structures;
    return {
      note: document.querySelector('#mol-note')?.textContent,
      before: window.__testBefore,
      after: structures.flatMap(s => s.components.flatMap(c => c.representations
        .filter(r => r.cell.transform.params.type.name === 'cartoon')
        .map(r => r.cell.obj.data.repr.props.visuals.slice()))),
      gaps: structures.reduce((n, s) => n + s.cell.obj.data.units.reduce((m, u) => m + u.gapElements.length, 0), 0),
    };
  });
  console.log(JSON.stringify(result));
  if (!result.note?.includes('Final atomistic snapshot')) throw new Error('The simulation snapshot was not displayed');
  if (!result.before.some(v => v.includes('polymer-gap')) || !result.gaps) throw new Error('No polymer gap markers found before filtering');
  if (!result.after.length || result.after.some(v => v.includes('polymer-gap') || !v.includes('polymer-trace'))) throw new Error('Cartoon visuals were not filtered correctly');
} finally {
  await browser.close();
}
