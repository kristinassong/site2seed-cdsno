#!/usr/bin/env python3
"""Step 1. Make and draw a tree of the species in the species sheet.

The relationships come from NCBI Taxonomy, looked up by species name (needs internet).
The tree is a cladogram: it shows relationships only, and branch lengths mean nothing.

Each species also gets a clade. The optional sheet column `clade` is used where it is filled in;
otherwise the clade is the species' first NCBI group below Eukaryota (e.g. Opisthokonta, Sar).

<prefix>.nwk         the tree (used by steps 4 and 5)
<prefix>.svg         the tree as a figure, coloured by clade
<prefix>_clades.tsv  species, clade, clade_source (sheet or ncbi); used by step 3

usage: species_tree.py --species species.tsv --out-prefix species_tree
"""
import argparse
import csv
import json
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

COLOURS = ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#56B4E9', '#7F3C8D', '#666666']
NCBI = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
ROW, STEP, LEFT, TOP, GREY = 34, 95, 95, 70, '#444444'


def parse_newick(text):
    tokens = re.findall(r'[(),;]|[^(),;\s]+', text)
    i = 0

    def node():
        nonlocal i
        kids = []
        if tokens[i] == '(':
            while tokens[i] in '(,':
                i += 1
                kids.append(node())
            if tokens[i] != ')':
                raise ValueError
            i += 1
        name = ''
        if tokens[i] not in '(),;':
            name = tokens[i].split(':')[0]
            i += 1
        return {'name': name, 'kids': kids}

    try:
        root = node()
        if tokens[i] != ';':
            raise ValueError
    except (IndexError, ValueError):
        sys.exit('ERROR: the species tree is not valid Newick')
    return root


def ncbi(tool, **query):
    """One NCBI E-utilities request, tried 4 times."""
    data = urllib.parse.urlencode({'db': 'taxonomy', **query}).encode()
    for attempt in range(4):
        try:
            with urllib.request.urlopen(NCBI + tool, data=data, timeout=60) as reply:
                return reply.read()
        except OSError as e:
            error = e
            time.sleep(2 ** attempt)
    sys.exit(f'ERROR: could not reach NCBI Taxonomy ({error}). This step needs internet access.')


def ncbi_lineages(species):
    """The NCBI lineage (root first, species excluded) of each species."""
    names = {s.replace('_', ' '): s for s in species}
    term = ' OR '.join(f'"{n}"[Scientific Name]' for n in names)
    ids = json.loads(ncbi('esearch.fcgi', term=term, retmode='json', retmax=10 * len(names)))['esearchresult']['idlist']
    lineage = {}
    if ids:
        time.sleep(0.5)                            # NCBI allows 3 requests per second
        for taxon in ET.fromstring(ncbi('efetch.fcgi', id=','.join(ids), retmode='xml')).findall('Taxon'):
            name = taxon.findtext('ScientificName')
            if name in names:
                lineage[names[name]] = [t.findtext('ScientificName') for t in taxon.findall('LineageEx/Taxon')]
    missing = [s for s in species if s not in lineage]
    if missing:
        sys.exit(f'ERROR: not found in NCBI Taxonomy: {", ".join(missing)}. '
                 'Use the current scientific name.')
    return lineage


def ncbi_clade(lineage):
    """The first group below Eukaryota; for a non-eukaryote, the first group below the root."""
    if 'Eukaryota' in lineage:
        below = lineage[lineage.index('Eukaryota') + 1:]
    else:
        below = [g for g in lineage if g != 'cellular organisms'][1:]
    return below[0] if below else lineage[-1]


def tree_from_lineages(species, lineage):
    """Join the lineages; branch points are named after the last shared group."""
    root = {'name': 'root', 'kids': []}
    for s in species:                              # sheet order decides the order of the branches
        n = root
        for group in lineage[s] + [s]:
            label = group if group == s else re.sub(r"[^\w.-]+", '_', group)
            child = next((k for k in n['kids'] if k['name'] == label), None)
            if child is None:
                child = {'name': label, 'kids': []}
                n['kids'].append(child)
            n = child
    return root


def tips(n):
    return [n] if not n['kids'] else [t for k in n['kids'] for t in tips(k)]


def prune(n, keep):
    """Keep the wanted tips; an internal node left with one child is replaced by that child."""
    if not n['kids']:
        return n if n['name'] in keep else None
    kids = [k for k in (prune(k, keep) for k in n['kids']) if k]
    if len(kids) < 2:
        return kids[0] if kids else None
    return {'name': n['name'], 'kids': kids}


def newick(n):
    return (f"({','.join(map(newick, n['kids']))})" if n['kids'] else '') + n['name']


def depth(n):
    return 1 + max(map(depth, n['kids'])) if n['kids'] else 0


def draw(root, clade, source):
    groups = list(dict.fromkeys(clade[t['name']] for t in tips(root)))
    colour = {g: COLOURS[i % len(COLOURS)] for i, g in enumerate(groups)}
    tip_x = LEFT + depth(root) * STEP
    out, rows = [], []

    def place(n, level):
        members = {clade[t['name']] for t in tips(n)}
        n['colour'] = colour[members.pop()] if len(members) == 1 else GREY
        if n['kids']:
            n['x'] = LEFT + level * STEP
            for k in n['kids']:
                place(k, level + 1)
            n['y'] = (n['kids'][0]['y'] + n['kids'][-1]['y']) / 2
        else:
            n['x'], n['y'] = tip_x, TOP + len(rows) * ROW
            rows.append(n)

    def line(x1, y1, x2, y2, c, w=2.2):
        out.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}" '
                   'stroke-linecap="square"/>')

    def branches(n):
        if not n['kids']:
            return
        line(n['x'], n['kids'][0]['y'], n['x'], n['kids'][-1]['y'], n['colour'])
        for k in n['kids']:
            line(n['x'], k['y'], k['x'], k['y'], k['colour'])
            branches(k)
        out.append(f'<text x="{n["x"] - 4}" y="{n["y"] - 5}" text-anchor="end" font-size="10.5" '
                   f'fill="{n["colour"]}">{n["name"]}</text>')

    place(root, 0)
    line(root['x'] - 18, root['y'], root['x'], root['y'], root['colour'])
    branches(root)
    for t in rows:
        out.append(f'<circle cx="{t["x"]}" cy="{t["y"]}" r="3" fill="{t["colour"]}"/>')
        out.append(f'<text x="{t["x"] + 8}" y="{t["y"] + 4.5}" font-size="14" font-style="italic" '
                   f'fill="#1a1a1a">{t["name"].replace("_", " ")}</text>')
    bar_x, start = tip_x + 225, 0                  # one bar per run of tips in the same clade
    for i, t in enumerate(rows):
        g = clade[t['name']]
        if i + 1 == len(rows) or clade[rows[i + 1]['name']] != g:
            y1, y2 = rows[start]['y'] - 11, t['y'] + 11
            line(bar_x, y1, bar_x, y2, colour[g], 4)
            out.append(f'<text x="{bar_x + 10}" y="{(y1 + y2) / 2 + 5}" font-size="14" font-weight="bold" '
                       f'fill="{colour[g]}">{g}</text>')
            start = i + 1
    width, height = bar_x + 150, TOP + len(rows) * ROW + 20
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
            f'viewBox="0 0 {width} {height}" font-family="Helvetica, Arial, sans-serif">\n'
            f'<rect width="{width}" height="{height}" fill="white"/>\n'
            f'<text x="40" y="34" font-size="17" font-weight="bold" fill="#1a1a1a">Species tree</text>\n'
            + '\n'.join(out)
            + f'\n<text x="40" y="{height - 10}" font-size="10.5" fill="#777">{source} '
              'Branch lengths are not to scale.</text>\n</svg>\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--species', required=True)
    ap.add_argument('--out-prefix', required=True)
    a = ap.parse_args()

    with open(a.species, newline='') as fh:
        rows = list(csv.DictReader(fh, delimiter='\t'))
    species = [r['species'] for r in rows]
    if len(set(species)) != len(species):
        sys.exit(f'ERROR: {a.species}: a species is listed twice')
    lineage = ncbi_lineages(species)
    clade, how = {}, {}
    for r in rows:
        given = (r.get('clade') or '').strip()
        if given and given != 'NA':
            clade[r['species']], how[r['species']] = given, 'sheet'
        else:
            clade[r['species']], how[r['species']] = ncbi_clade(lineage[r['species']]), 'ncbi'
    tree = prune(tree_from_lineages(species, lineage), clade)
    source = 'Relationships from NCBI Taxonomy.'
    with open(f'{a.out_prefix}_clades.tsv', 'w') as fh:
        fh.write('species\tclade\tclade_source\n')
        fh.writelines(f'{s}\t{clade[s]}\t{how[s]}\n' for s in species)
    with open(f'{a.out_prefix}.nwk', 'w') as fh:
        fh.write(newick(tree) + ';\n')
    with open(f'{a.out_prefix}.svg', 'w') as fh:
        fh.write(draw(tree, clade, source))


if __name__ == '__main__':
    main()
