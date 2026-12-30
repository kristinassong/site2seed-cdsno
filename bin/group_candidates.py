#!/usr/bin/env python3
"""Step 3. Find the snoRNAs that are worth comparing: those that guide the same or a neighbouring Nm site.

Sites with data problems were already left out in step 2. Every site is one of these (case in <summary>):
  conserved    guided in --min-species or more species
  one_species  guided by two or more snoRNAs, but in too few species. Often copies of one snoRNA; step 4
               compares them, so that copies can be told from different snoRNAs
  one_snorna   guided by a single snoRNA: nothing to compare, unless a neighbouring site matches
  insert       like conserved, but in an rRNA insert (in_model = no), where species are not reliably aligned.
               Compared as well
Any site can also match a neighbouring one (neighbour_groups in <summary>, see below).

<outdir>/<site_id>.tsv  one per site with two or more snoRNAs: the snoRNAs to compare in step 4
<summary>               every site
<neighbours>            pairs of neighbouring sites
<no-partner>            snoRNAs without a candidate in another species, with their sequence. They may have
                        homologs in species that are not in the input

Neighbouring sites. A guide can gain or lose one or two nucleotides next to its box, and then modifies another position
in the rRNA (a slippery site), whatever nucleotide is there. A published position can be off by one, and the
alignment can shift by one too. So two modified columns at most --max-distance apart (1 = side by side) also get a group
(<rrna>_<column>-<column>.tsv), if together they have two or more snoRNAs. One species is enough: a copied gene can
shift its guide as well. In <neighbours>, nucleotide is given once if it is the same at both sites, else for
site_a/site_b (several at a site: G,U). The sites are never joined and keep their own group. Nothing else is asked
here: like sharing a site, this only makes snoRNAs candidates. Guides and boxes are for step 4. Sites in
rRNA inserts can take part.

Clades come from step 1b (species_tree_clades.tsv) and are added as a column after species.

usage: group_candidates.py --site-columns site_columns.tsv --snornas *_snoRNA.rfam.tsv
                           --clades species_tree_clades.tsv --min-species 2 --max-distance 2
                           --outdir groups --summary site_summary.tsv
                           --neighbours neighbouring_sites.tsv --no-partner snornas_without_partner.tsv
"""
import argparse
import csv
import itertools
import os
import sys
from collections import defaultdict

SUMMARY = ['site_id', 'rrna', 'alignment_column', 'model_position', 'reference_position', 'case',
           'neighbour_groups', 'n_species', 'n_clades', 'n_snornas', 'species', 'clades']
GROUP = ['group_id', 'site_id', 'species', 'clade', 'snorna_id', 'rrna', 'rrna_name', 'position', 'nucleotide',
         'alignment_column', 'guide_box', 'found_box', 'box_distance', 'guide_check', 'found_guide']
NEIGHBOURS = ['group_id', 'rrna', 'nucleotide', 'n_species', 'site_a', 'case_a', 'snornas_a', 'site_b', 'case_b',
              'snornas_b']
NO_PARTNER = ['species', 'clade', 'snorna_id', 'name', 'sites', 'rfam_id', 'rfam_family', 'clan_id', 'accession',
              'start', 'end', 'strand', 'sequence']


def die(msg):
    sys.exit(f'ERROR: {msg}')


def write_tsv(path, header, rows):
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, header, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def write_group(outdir, group, rows):
    write_tsv(os.path.join(outdir, f'{group}.tsv'), GROUP,
              [{'group_id': group, **{c: r[c] for c in GROUP[1:]}} for r in rows])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--site-columns', required=True)
    ap.add_argument('--snornas', required=True, nargs='+')
    ap.add_argument('--clades', required=True)
    ap.add_argument('--min-species', required=True, type=int)
    ap.add_argument('--max-distance', required=True, type=int, help='columns between two neighbouring sites, 1 = side by side')
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--summary', required=True)
    ap.add_argument('--neighbours', required=True)
    ap.add_argument('--no-partner', required=True)
    a = ap.parse_args()
    if a.min_species < 2:
        die('--min_species must be at least 2: a site in one species is not conserved')

    if a.max_distance < 0:
        die('--max_site_distance cannot be negative (0 = no neighbouring sites)')

    with open(a.clades, newline='') as fh:
        clade = {r['species']: r['clade'] for r in csv.DictReader(fh, delimiter='\t')}

    snorna = {}
    for path in a.snornas:
        with open(path, newline='') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                snorna[r['species'], r['snorna_id']] = r

    sites = {}
    with open(a.site_columns, newline='') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['species'] not in clade:
                die(f'{a.clades}: no clade for {r["species"]}')
            r['clade'] = clade[r['species']]
            sites.setdefault(r['site_id'], []).append(r)

    os.makedirs(a.outdir, exist_ok=True)
    summary, compared, partnered = [], False, set()       # partnered: compared with another species
    for site_id, rows in sites.items():
        rows.sort(key=lambda r: (r['clade'], r['species'], r['snorna_id']))
        species = sorted({r['species'] for r in rows})
        groups = sorted({r['clade'] for r in rows})
        n = len({(r['species'], r['snorna_id']) for r in rows})
        if len(species) >= a.min_species:
            case = 'conserved' if rows[0]['in_model'] == 'yes' else 'insert'
        else:
            case = 'one_species' if n > 1 else 'one_snorna'
        if n > 1:
            compared = True
            write_group(a.outdir, site_id, rows)
            if len(species) > 1:
                partnered |= {(r['species'], r['snorna_id']) for r in rows}
        first = rows[0]
        summary.append({
            'site_id': site_id,
            'rrna': first['rrna'],
            'alignment_column': first['alignment_column'],
            'model_position': first['model_position'],
            'reference_position': first['reference_position'],
            'case': case,
            'n_species': len(species),
            'n_clades': len(groups),
            'n_snornas': n,
            'species': ','.join(species),
            'clades': ','.join(groups),
        })

    # Neighbouring sites: two modified columns at most --max-distance apart
    case = {s['site_id']: s['case'] for s in summary}
    column = {(rows[0]['rrna'], int(rows[0]['alignment_column'])): rows for rows in sites.values()}
    listed = lambda rows: ','.join(f'{r["species"]}:{r["snorna_id"]}' for r in rows)       # noqa: E731
    neighbours, groups_at = [], defaultdict(list)
    for (rrna, c), d in itertools.product(sorted(column), range(1, a.max_distance + 1)):
        x, y = column[rrna, c], column.get((rrna, c + d), [])
        species = {r['species'] for r in x + y}
        if len({(r['species'], r['snorna_id']) for r in x + y}) < 2 or not y:      # one snoRNA can guide both sites
            continue
        group = f'{rrna}_{c}-{c + d}'
        write_group(a.outdir, group, x + y)
        compared = True
        if len(species) > 1:
            partnered |= {(r['species'], r['snorna_id']) for r in x + y}
        for rows in (x, y):
            groups_at[rows[0]['site_id']].append(group)
        found = [','.join(sorted({r['nucleotide'] for r in rows})) for rows in (x, y)]
        neighbours.append({'group_id': group, 'rrna': rrna, 'nucleotide': '/'.join(dict.fromkeys(found)),
                           'n_species': len(species),
                           'site_a': x[0]['site_id'], 'case_a': case[x[0]['site_id']], 'snornas_a': listed(x),
                           'site_b': y[0]['site_id'], 'case_b': case[y[0]['site_id']], 'snornas_b': listed(y)})
    write_tsv(a.neighbours, NEIGHBOURS, neighbours)
    write_tsv(a.summary, SUMMARY, [{**s, 'neighbour_groups': ','.join(groups_at[s['site_id']]) or 'NA'} for s in summary])
    if not compared:
        die('nothing to compare: every site is guided by a single snoRNA, and there are no neighbouring sites')

    where = defaultdict(list)
    for r in (r for rows in sites.values() for r in rows):
        if r['site_id'] not in where[r['species'], r['snorna_id']]:
            where[r['species'], r['snorna_id']].append(r['site_id'])
    write_tsv(a.no_partner, NO_PARTNER, [
        {**{c: snorna[k].get(c, 'NA') for c in NO_PARTNER}, 'clade': clade[k[0]], 'sites': ','.join(where[k])}
        for k in sorted(where) if k not in partnered])


if __name__ == '__main__':
    main()
