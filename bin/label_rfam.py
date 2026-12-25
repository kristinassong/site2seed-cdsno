#!/usr/bin/env python3
"""Step 2b. Label every snoRNA with the Rfam family it matches now. The labels never affect the grouping.

  label_rfam.py fasta --snornas X_snoRNA.validated.tsv --out X.fa       sequences for cmscan
  label_rfam.py table --snornas X_snoRNA.validated.tsv --hits X.tblout --out X_snoRNA.rfam.tsv

The hits are those of cmscan --cut_ga --fmt 2 with the Rfam clans: only matches above the family's own Rfam
threshold (GA) are kept. If two families of a clan match the same place, the lower-scoring one is left out.

Columns added to the snoRNA table (NA = no match, or a sequence that step 1 could not use):
  rfam_id      accession of the family with the best score, e.g. RF00069
  rfam_family  its name, e.g. SNORD24
  clan_id      its clan; NA if the family is in none
  rfam_score   bit score of the match
"""
import argparse
import csv
import sys

NEW = ['rfam_id', 'rfam_family', 'clan_id', 'rfam_score']


def read_tsv(path):
    with open(path, newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        return list(reader.fieldnames), list(reader)


def read_hits(path):
    """Row number -> (score, accession, name, clan) of its best hit."""
    hits = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            f = line.split()
            name, accession, query, clan, score, overlap = f[1], f[2], int(f[3]), f[5], float(f[16]), f[19]
            if overlap == '=':                     # overlaps a better hit of the same clan
                continue
            if query not in hits or score > hits[query][0]:
                hits[query] = (score, accession, name, 'NA' if clan == '-' else clan)
    return hits


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('mode', choices=['fasta', 'table'])
    ap.add_argument('--snornas', required=True)
    ap.add_argument('--hits', help='cmscan --fmt 2 --tblout file')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    if a.mode == 'table' and not a.hits:
        ap.error('table needs --hits')
    header, rows = read_tsv(a.snornas)

    if a.mode == 'fasta':                          # named by row number: IDs may be repeated or hold odd characters
        with open(a.out, 'w') as fh:
            for n, r in enumerate(rows, 1):
                if r['usable'] == 'yes':
                    fh.write(f'>{n}\n{r["sequence"]}\n')
        return

    hits, labelled = read_hits(a.hits), 0
    for n, r in enumerate(rows, 1):
        r.update(dict.fromkeys(NEW, 'NA'))
        if n in hits:
            labelled += 1
            score, r['rfam_id'], r['rfam_family'], r['clan_id'] = hits[n]
            r['rfam_score'] = f'{score:.1f}'
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, header + NEW, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print(f'{labelled} of {len(rows)} snoRNAs match an Rfam family', file=sys.stderr)


if __name__ == '__main__':
    main()
