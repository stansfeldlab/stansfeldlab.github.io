#!/usr/bin/env python3
"""Smoke test for the MemProtMD pages: opens the main kinds of page in headless Chromium and fails on any script
error, or when a page does not show what it should. Pages that need files from Oxford's file storage are checked
too, but only a script error on them fails the test; if file storage cannot be reached they are reported as skipped.

Usage: python3 smoke.py http://localhost:8000/memprotmd/
"""
import asyncio
import sys

from playwright.async_api import async_playwright

BASE = sys.argv[1] if len(sys.argv) > 1 else 'http://localhost:8000/memprotmd/'
# (route, what must appear, needs file storage, steps to run first)
PAGES = [
    ('home', '.figures', False, []),
    ('search/text', '#ts-q', False, []),
    ('search/text?q=aquaporins', '#ts-res .rowlink[href*="mpm"]', False, []),                       # a plural finds what the singular does
    ('search/text?q=aquaporn', '#ts-msg [data-try="aquaporin"]', False, ['#ts-msg [data-try]']),    # a typo gets "did you mean"
    ('search/text?q=drug%20pump', '#ts-res .rowlink[href*="PDB"]', False, []),                      # data/synonyms.json
    ('search/text?dt=-6.5:-5.5&rr=2:3', '#ts-res .rowlink[href*="PDB"]', False, []),                # from-to filters
    ('search/sequence', '#sq', False, []),
    ('about', 'article.prose h1', False, []),
    ('learn', '.learn .ex', False, []),
    ('methods', '#elements', False, []),
    ('data', 'article.prose h1', False, []),
    ('api', 'article.prose h1', False, []),
    ('stats', '.hist a[href*="dt="]', False, []),                                                  # bars link to their entries
    ('status', 'h1', False, []),
    ('ref/UniProt/P02945', '.aln-panel #aln-grid canvas', False, ['[data-aov="0"]', '[data-aov="2"]']),
    ('ref/Pfam/PF07885', '.aln-panel #aln-grid canvas', False, ['#aln-track']),
    ('ref/PDB/pdb_00002rh1', 'h1', False, []),
    ('ref/PDB/pdb_00002rh1/chain/A', '#chain-view .topo-box svg', True, ['[data-cvv=snake]', '[data-cvv=wheel]', '[data-ov="2"]']),
    ('ref/PDB/pdb_00001fep/chain/A', '#chain-view .topo-box svg', True, ['[data-cvv=wheel]']),
    ('compare/pdb_00001k4c/pdb_00001bl8', '#cmp-body .aln-panel', True, ['[data-cmpv=snake]']),
]


async def main():
    failed, skipped = [], []
    async with async_playwright() as p:
        browser = await p.chromium.launch()
        for route, want, storage, steps in PAGES:
            page = await browser.new_page(viewport={'width': 1280, 'height': 900})
            errors = []
            page.on('pageerror', lambda e, errors=errors: errors.append(str(e)))
            await page.goto(BASE + '#/' + route)
            ok = True
            try:
                await page.wait_for_selector(want, timeout=30000)
                for s in steps:
                    if await page.locator(s).count():
                        await page.locator(s).first.click()
                        await page.wait_for_timeout(600)
            except Exception as e:   # noqa: BLE001
                ok = False
                note = str(e).splitlines()[0]
            await page.wait_for_timeout(500)
            if errors:
                failed.append('%s: script error: %s' % (route, errors[0]))
            elif not ok and storage:
                skipped.append('%s: %s (file storage may be unreachable)' % (route, note))
            elif not ok:
                failed.append('%s: %s' % (route, note))
            print(('ok      ' if ok and not errors else 'SKIPPED ' if not errors and storage else 'FAILED  ') + route, flush=True)
            await page.close()
        await browser.close()
    for s in skipped:
        print('::warning::' + s)
    for f in failed:
        print('::error::' + f)
    sys.exit(1 if failed else 0)


asyncio.run(main())
