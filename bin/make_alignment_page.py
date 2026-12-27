#!/usr/bin/env python3
"""Step 2e. Make a web page of the rRNA alignments with every Nm site and its guide snoRNAs.

The page is one HTML file that holds its own data, so it opens straight from disk. Clicking an Nm site lists
the snoRNAs that guide it in every species, with their Rfam family and clan from step 2b.

usage: make_alignment_page.py --site-columns site_columns.tsv --alignments *_cmalign.fa --pieces *_pieces.tsv
                              --snornas *_snoRNA.rfam.tsv --clades species_tree_clades.tsv --tree species_tree.nwk
                              --reference Homo_sapiens --release 15.2 --template nm_alignment.html --out page.html
                              [--references references.tsv]
"""
import argparse
import csv
import json
import os
import re
import sys

from map_sites import read_alignment
from species_tree import parse_newick, tips

ORDER = ['5.8S', 'SSU', 'LSU']                 # order of the tabs
SOURCES = {'snopy': 'snOPY', 'snoDB3': 'snoDB 3'}


def die(msg):
    sys.exit(f'ERROR: {msg}')


def read_tsv(path):
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def known(value):
    return '' if value in ('', 'NA', None) else value


def reference_name(text):
    """Sloan_et_al_2016 -> Sloan et al. 2016"""
    return SOURCES.get(text) or text.replace('_et_al_', ' et al. ').replace('_', ' ')


def read_references(path):
    """Name shown on the page -> its link and journal, from a table with reference, url and journal."""
    out = {}
    for r in read_tsv(path) if path else []:
        if not r.get('reference') or 'url' not in r:
            die(f'{path}: columns reference and url are required')
        url = known(r['url'])
        if url and not url.startswith(('https://', 'http://')):
            die(f'{path}: {r["reference"]}: the url must start with https:// or http://')
        if url:
            out[reference_name(r['reference'])] = {'url': url, 'journal': known(r.get('journal'))}
    return out


def rrna_sources(path, pieces):
    """FASTA record -> where its sequence comes from (the text after the name)."""
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                name, _, source = line[1:].strip().partition(' ')
                if name in pieces:                              # joined: the sources of its pieces
                    parts = [p['source'] for p in pieces[name]]
                    accessions = {p.split(':')[0] for p in parts}
                    source = f'{accessions.pop()} ({len(parts)} pieces)' if len(accessions) == 1 else '; '.join(parts)
                out[name] = reference_name(source) if '_et_al_' in source else source
    return out


def piece_label(name):
    """The part of a species' rRNA that a site's own numbering refers to, if its rRNA is in pieces."""
    m = re.search(r'_(alpha|beta)$|_frag(\d+)$', name)
    return '' if not m else {'alpha': 'α', 'beta': 'β'}.get(m[1]) or f'frag {m[2]}'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--site-columns', required=True)
    ap.add_argument('--alignments', required=True, nargs='+')
    ap.add_argument('--pieces', required=True, nargs='+')
    ap.add_argument('--snornas', required=True, nargs='+')
    ap.add_argument('--clades', required=True)
    ap.add_argument('--tree', required=True)
    ap.add_argument('--reference', required=True)
    ap.add_argument('--references', help='links of the papers and databases')
    ap.add_argument('--release', required=True)
    ap.add_argument('--template', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    with open(a.tree) as fh:
        species = [t['name'] for t in tips(parse_newick(fh.read()))]
    clade = {r['species']: r['clade'] for r in read_tsv(a.clades)}
    clades = list(dict.fromkeys(clade[s] for s in species))
    pieces = {}
    for path in a.pieces:
        for r in read_tsv(path):
            pieces.setdefault(r['joined_id'], []).append(r)
    snorna = {}
    for path in a.snornas:
        for r in read_tsv(path):
            if r['usable'] == 'yes':
                snorna[r['species'], r['snorna_id']] = r

    sources = {s: {'rrna': {}, 'references': []} for s in species}
    alignments, row_of = {}, {}
    files = {os.path.basename(p).replace('_cmalign.fa', ''): p for p in a.alignments}
    for rrna in sorted(files, key=lambda m: ORDER.index(m) if m in ORDER else len(ORDER)):
        rows, origin = read_alignment(files[rrna]), rrna_sources(files[rrna], pieces)
        records = {s: [k for k in rows if k.startswith(s + '_')] for s in species}
        shown = []
        for s in species:
            if len(records[s]) > 1:
                die(f'{files[rrna]}: more than one row for {s}')
            for k in records[s]:
                row_of[rrna, s] = len(shown)
                label = k[len(s) + 1:].removesuffix('_rRNA')
                shown.append({'species': s, 'label': label, 'seq': rows[k]})
                sources[s]['rrna'][rrna] = origin[k]
        width = len(shown[0]['seq'])
        inserts = [i for i in range(width) if all(r['seq'][i] == '.' or r['seq'][i].islower() for r in shown)]
        reference = next((r for r in shown if r['species'] == a.reference), None)
        positions, n = {}, 0
        for i, ch in enumerate(reference['seq'] if reference else ''):
            if ch.isalpha():
                n += 1
                positions[i] = n
        alignments[rrna] = {'length': width, 'rows': shown, 'insert': inserts, 'human_pos': positions,
                            'ref_label': reference['label'] if reference else rrna, 'sites': {}}

    for r in read_tsv(a.site_columns):
        s, column = r['species'], int(r['alignment_column']) - 1
        row = row_of[r['rrna'], s]
        page = alignments[r['rrna']]
        if page['rows'][row]['seq'][column].upper().replace('T', 'U') != r['nucleotide']:
            die(f'{s} {r["snorna_id"]} {r["rrna_name"]} {r["position"]}: not {r["nucleotide"]} in the alignment')
        if known(r['reference_position']) != str(page['human_pos'].get(column, '')):
            die(f'{r["site_id"]}: the reference position differs from that of step 2d')
        site = page['sites'].setdefault((row, column), {
            'row': row, 'col': column, 'species': s, 'rRNA': r['rrna_name'], 'pos': int(r['position']),
            'nt': r['nucleotide'], 'piece': piece_label(r['rrna_name']), 'snoRNAs': []})
        guide = snorna[s, r['snorna_id']]
        site['snoRNAs'].append({'id': r['snorna_id'], 'name': known(guide['name']) or r['snorna_id'],
                                'rfam': known(guide['rfam_id']), 'family': known(guide['rfam_family']),
                                'clan': known(guide['clan_id'])})
        for name in known(r['reference']).split(','):
            if name and reference_name(name) not in sources[s]['references']:
                sources[s]['references'].append(reference_name(name))
    for page in alignments.values():
        page['sites'] = [page['sites'][k] for k in sorted(page['sites'])]        # species in tree order
    for s in sources.values():
        s['references'].sort()

    data = {'order': species, 'clades': clades, 'group': {s: clades.index(clade[s]) % 8 for s in species},
            'reference': a.reference, 'release': a.release, 'links': read_references(a.references),
            'sources': sources, 'alignments': alignments}
    with open(a.template) as fh:
        template = fh.read()
    if template.count('__DATA__') != 1:
        die(f'{a.template}: __DATA__ must occur once')
    with open(a.out, 'w') as fh:
        fh.write(template.replace('__DATA__', json.dumps(data, separators=(',', ':'), ensure_ascii=False).replace('<', '\\u003c')))


if __name__ == '__main__':
    main()
