"""Open and closed forms of one channel, by the width of the permeation path that memplug.py measured.

Two entries are a pair when they hold the same proteins (tags, antibodies and calmodulin aside) in the same number of
copies, one path is too narrow for water or predicted to dry out, the other lets water through and is at least GAP wider,
and the residues that narrow the one are there in the other, as is the start of its chain where that could line the pore:
a pore can look open because its gate was cut off or not seen.
One pair for each channel: the largest difference, moved by what the titles say. A width is no proof of a state.

  pairs.py <memprotmd folder>   writes data/lumens/pairs.json {"pairs": [[UniProt, closed, open]], "min": {entry: radius}}
"""
import collections
import csv
import functools
import json
import os
import re
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from snapshot import NOT_CHANNEL  # noqa: E402

WATER, GAP, STRAY = 1.4, 1.0, 8.0
# fusion partners, antibodies, calmodulin and FKBP: beside a channel, not of it
BESIDE = set('P42212 P0ABE7 P0AEX9 P0AEY0 P00720 P01868 P01837 P0DP23 P0DP24 P0DP25 P0DP29 P0DP33 P62158 P62942 P68106'.split())
AA1 = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(), 'ARNDCQEGHILKMFPSTWYV'))
HALFWAY = re.compile(r'pre-?open|partial|semi|intermediate|open[- ]inactivated|desensiti', re.I)
OPEN = re.compile(r'\b(open|opened|conducting|activated)\b', re.I)
CLOSED = re.compile(r'(?<!-)\b(closed|resting|apo|shut|non-?conducting)\b', re.I)


def says(title):
    """1 where a title says open, -1 closed, 0 neither, both or something between"""
    if HALFWAY.search(title):
        return 0
    return bool(OPEN.search(title)) - bool(CLOSED.search(title))


def could_be_closed(title):
    return bool(CLOSED.search(title)) or not OPEN.search(re.sub(r'pre-?open', '', title, flags=re.I))


def straight(path):
    """Does the path keep to one pore? One that wanders sideways, or is so wide that nothing lines it, is not the pore."""
    way = path.get('way') or []
    if not path.get('line') or path.get('both') or not way:
        return bool(path.get('line'))
    x, y = (statistics.median(w[k] for w in way) for k in (0, 1))
    return max((w[0] - x) ** 2 + (w[1] - y) ** 2 for w in way) <= STRAY ** 2


def cut_short(mine, theirs):
    """Does the wider form start later than the narrower, by residues that can fold into a pore from its mouth?"""
    first = [min(min(n) for n, _ in s if n) for s in (mine, theirs) if any(n for n, _ in s)]
    return len(first) == 2 and first[0] + 5 < first[1] <= 60


def numbered(segments, seq):
    """{residue number: place in seq}, from where each unbroken run starts [[place, number]]"""
    out, n, starts = {}, None, dict(map(tuple, segments))
    for i, a in enumerate(seq):
        n = starts.get(i, n)
        if a != '-' and n is not None:
            out[n] = i
            n += 1
    return out


def there(name, number, mine, theirs):
    """Is residue `name number` of one structure in the other? mine: [(numbers, sequence)], theirs: [sequence]; None: not known.
    Found by the residues round it, as numbering differs, and it may have been mutated."""
    for nums, seq in mine:
        i = nums.get(number)
        if i is None or seq[i] != AA1.get(name.upper()):
            continue
        left, right = seq[max(0, i - 6):i].split('-')[-1], seq[i + 1:i + 7].split('-')[0]
        if len(left) + len(right) < 5:
            continue
        for s in theirs:
            s = s.replace('-', '')
            around = '(?=(%s))'
            whole = [m.start() for k in range(max(0, len(left) - 5), len(left) + 1) for w in [left[k:] + '.' + right[:max(0, 5 - len(left[k:]))]]
                     if len(w) >= 6 for m in re.finditer(around % w, s)]
            if whole:
                return True
        return False
    return None


def pairs(records, titles, proteins, copies, seqs):
    """records: {entry: MemPlug record}; seqs: entry -> [(numbers, sequence)]. One [UniProt, closed, open] for each channel."""
    groups = collections.defaultdict(list)
    for p, d in records.items():
        own = frozenset(proteins.get(p, ())) - BESIDE
        if own and d.get('channel') and d.get('pore'):
            groups[own].append(p)
    out, seen = [], {}
    for own, members in groups.items():
        if len(members) < 2:
            continue
        r = {p: records[p]['pore']['min'] for p in members}
        seen.update(r)
        dry = {p for p in members if (records[p]['pore'].get('dewet') or {}).get('dry')}
        good = [p for p in members if straight(records[p]['pore'])]
        shut = [p for p in good if r[p] < WATER or p in dry]
        wide = [p for p in good if r[p] >= WATER and p not in dry]
        tried = sorted(((r[b] - r[a] + says(titles.get(b, '')) - says(titles.get(a, '')), a, b) for a in shut for b in wide
                        if r[b] - r[a] >= GAP and could_be_closed(titles.get(a, '')) and not CLOSED.search(titles.get(b, ''))), key=lambda x: (-x[0], x[1], x[2]))
        for _, a, b in tried:
            if copies(a) and copies(b) and copies(a) != copies(b):
                continue
            if cut_short(seqs(a), seqs(b)):
                continue
            theirs = [s for _, s in seqs(b)]
            gate = [x.split() for x in records[a]['pore'].get('line') or []]
            found = [there(x[0], int(x[1]), seqs(a), theirs) for x in gate if len(x) == 2 and re.fullmatch(r'\d+', x[1])]
            if theirs and found and all(found):
                out.append([sorted(own)[0], a, b])
                break
    return sorted(out, key=lambda x: (r_gap(records, x), x[1])), seen


def r_gap(records, x):
    return records[x[1]]['pore']['min'] - records[x[2]]['pore']['min']


def main(site):
    data = lambda *p: os.path.join(site, 'data', *p)      # noqa: E731
    table = {r['pdb_id']: r for r in csv.DictReader(open(data('entries.tsv')), delimiter='\t')}
    proteins = {p: set(re.findall(r'\w+', r['uniprot'])) for p, r in table.items()}
    records = {}
    for name in os.listdir(data('lumens')):
        if name.startswith('pdb_') and name[:-5] in table:
            d = json.load(open(data('lumens', name)))
            if d.get('channel') and d.get('pore') and not NOT_CHANNEL.search(table[name[:-5]]['title']):
                records[name[:-5]] = d

    def load(*p):
        try:
            return json.load(open(data(*p)))
        except (OSError, ValueError):
            return {}

    @functools.lru_cache(None)
    def aligned(u):
        return load('align', u + '.json').get('rows') or []

    @functools.lru_cache(None)
    def seqs(p):
        """the model's chains, from its snapshot table, or its rows in the alignments"""
        out = []
        for c in load('snapshot', p + '.json').get('chains') or []:
            at, segs = 0, []
            for run in re.finditer(r'(-?\d+)[A-Z]?(?::(-?\d+)[A-Z]?)?', c.get('num') or ''):
                a, b = int(run[1]), int(run[2] or run[1])
                segs.append([at, a])
                at += b - a + 1
            if at == len(c['res']):
                out.append((numbered(segs, c['res']), c['res']))
        if not out:
            out = [(numbered(r['num'], r['aa']), r['aa']) for u in sorted(proteins[p]) for r in aligned(u) if r['id'] == p]
        return out

    @functools.lru_cache(None)
    def copies(p):
        chains = load('snapshot', p + '.json').get('chains')
        if chains:
            return sum(c.get('copies', 1) for c in chains if c.get('tm_alpha') or c.get('tm_beta'))
        chains = (load('entries', p + '.json').get('sim') or {}).get('chains')
        return sum(c.get('count', 1) for c in chains if c.get('type') == 'membrane spanning') if isinstance(chains, list) else 0

    found, widths = pairs(records, {p: r['title'] for p, r in table.items()}, proteins, copies, seqs)
    new, path = json.dumps({'pairs': found, 'min': dict(sorted(widths.items()))}, separators=(',', ':')), data('lumens', 'pairs.json')
    changed = not os.path.exists(path) or open(path).read() != new
    with open(path, 'w') as f:
        f.write(new)
    print('Open and closed forms: %d pairs, among %d channel structures of proteins with more than one' % (len(found), len(widths)))
    return changed


if __name__ == '__main__':
    main(sys.argv[1])
