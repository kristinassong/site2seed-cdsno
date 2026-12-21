#!/usr/bin/env python3
"""Step 3. Find conserved Nm sites and list the snoRNAs that guide each one.

A site is conserved if at least --min-species species have a usable guide for it. Usable guides are
those with guide_check pass, degenerate_box or adjacent_site. Sites in rRNA inserts (in_model = no)
never count as conserved, because inserts are not reliably aligned between species.

<outdir>/<site_id>.tsv  one per conserved site: every snoRNA listed there. Only rows with
                        candidate = yes go on to the homology test; the others are kept to be reviewed
<summary>               every site, conserved or not

Clades come from step 1b (species_tree_clades.tsv) and are added as a column after species.

usage: group_candidates.py --site-columns site_columns.tsv --clades species_tree_clades.tsv --min-species 2
                           --outdir groups --summary conserved_sites.tsv
"""
import argparse
import csv
import os
import sys

USABLE = {'pass', 'degenerate_box', 'adjacent_site'}
SUMMARY = ['site_id', 'rrna', 'alignment_column', 'model_position', 'reference_position', 'conserved',
           'n_species', 'n_clades', 'n_candidates', 'n_not_candidates', 'species', 'clades',
           'species_without_usable_guide']


def die(msg):
    sys.exit(f'ERROR: {msg}')


def write_tsv(path, header, rows):
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, header, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--site-columns', required=True)
    ap.add_argument('--clades', required=True)
    ap.add_argument('--min-species', required=True, type=int)
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--summary', required=True)
    a = ap.parse_args()
    if a.min_species < 2:
        die('--min_species must be at least 2: a site in one species is not conserved')

    with open(a.clades, newline='') as fh:
        clade = {r['species']: r['clade'] for r in csv.DictReader(fh, delimiter='\t')}

    sites = {}
    with open(a.site_columns, newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        header = [c for c in reader.fieldnames if c != 'clade']
        header.insert(header.index('species') + 1, 'clade')
        for r in reader:
            if r['species'] not in clade:
                die(f'{a.clades}: no clade for {r["species"]}')
            r['clade'] = clade[r['species']]
            usable = r['guide_check'] in USABLE and r['in_model'] == 'yes'
            sites.setdefault(r['site_id'], []).append({'candidate': 'yes' if usable else 'no', **r})

    os.makedirs(a.outdir, exist_ok=True)
    summary = []
    for site_id, rows in sites.items():
        candidates = [r for r in rows if r['candidate'] == 'yes']
        species = sorted({r['species'] for r in candidates})
        groups = sorted({r['clade'] for r in candidates})
        conserved = len(species) >= a.min_species
        if conserved:
            rows.sort(key=lambda r: (r['candidate'] == 'no', r['clade'], r['species'], r['snorna_id']))
            write_tsv(os.path.join(a.outdir, f'{site_id}.tsv'), ['candidate'] + header, rows)
        first = rows[0]
        summary.append({
            'site_id': site_id,
            'rrna': first['rrna'],
            'alignment_column': first['alignment_column'],
            'model_position': first['model_position'],
            'reference_position': first['reference_position'],
            'conserved': 'yes' if conserved else 'no',
            'n_species': len(species),
            'n_clades': len(groups),
            'n_candidates': len({(r['species'], r['snorna_id']) for r in candidates}),
            'n_not_candidates': len({(r['species'], r['snorna_id']) for r in rows if r['candidate'] == 'no'}),
            'species': ','.join(species) or 'NA',
            'clades': ','.join(groups) or 'NA',
            'species_without_usable_guide': ','.join(sorted({r['species'] for r in rows} - set(species))) or 'NA',
        })
    write_tsv(a.summary, SUMMARY, summary)
    if not any(s['conserved'] == 'yes' for s in summary):
        die(f'no site has a usable guide in {a.min_species} or more species')


if __name__ == '__main__':
    main()
