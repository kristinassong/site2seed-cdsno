#!/usr/bin/env python3
"""Step 2d. Find the rRNA alignment column of every Nm site.

Adds these columns to the validated site tables. Sites that step 1 could not check are left out.
  site_id             <rrna>_<alignment_column>; sites with the same site_id are at the same place
  joined_position     position in the aligned rRNA. Differs from `position` only for rRNAs stored as
                      pieces (e.g. T. brucei 28S_beta), which are joined before the alignment
  alignment_column    column in the alignment (1-based). Changes if species are added or removed
  model_position      position in the Rfam model. Does not change with the species used
  in_model            no = the base is in an insert: it does not fit the model, and bases sharing an
                      insert column are not reliably aligned with each other
  reference_position  position of the same column in the reference species (NA if it has a gap there)

usage: map_sites.py --sites *_modifications.validated.tsv --alignments *_cmalign.fa --pieces *_pieces.tsv
                    --reference Homo_sapiens --out site_columns.tsv
"""
import argparse
import csv
import sys

NEW = ['joined_position', 'alignment_column', 'model_position', 'in_model', 'reference_position']


def die(msg):
    sys.exit(f'ERROR: {msg}')


def read_tsv(path):
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def read_alignment(path):
    rows, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith('>'):
                name = line[1:].split()[0]
                rows[name] = []
            elif line:
                rows[name].append(line)
    rows = {k: ''.join(v) for k, v in rows.items()}
    if len({len(v) for v in rows.values()}) != 1:
        die(f'{path}: rows have different lengths')
    return rows


def index_row(row):
    """For each base of an aligned row: (column, model position, in model, base). 1-based.

    In cmalign output, upper case and '-' are model columns; lower case and '.' are inserts.
    A base in an insert gets the model position just before it."""
    bases, model = [], 0
    for column, ch in enumerate(row, 1):
        if ch.isupper() or ch == '-':
            model += 1
        if ch.isalpha():
            bases.append((column, model, ch.isupper(), ch.upper().replace('T', 'U')))
    return bases


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--sites', required=True, nargs='+')
    ap.add_argument('--alignments', required=True, nargs='+')
    ap.add_argument('--pieces', required=True, nargs='+')
    ap.add_argument('--reference', required=True, help='species whose numbering is reported')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    index, reference = {}, {}                  # record -> its bases; record -> {column: reference position}
    for path in a.alignments:
        rows = read_alignment(path)
        indexed = {k: index_row(v) for k, v in rows.items()}
        mine = [k for k in rows if k.startswith(a.reference + '_')]
        if len(mine) > 1:
            die(f'{path}: more than one row for the reference species {a.reference}')
        ref = {b[0]: n for n, b in enumerate(indexed[mine[0]], 1)} if mine else {}
        for k in rows:
            if k in index:
                die(f'{path}: {k} is also in another alignment')
            index[k], reference[k] = indexed[k], ref

    pieces = {}                                # piece record -> (joined record, start of the piece)
    for path in a.pieces:
        for r in read_tsv(path):
            pieces[r['piece_id']] = (r['joined_id'], int(r['start']))

    out, header, skipped = [], None, 0
    for path in a.sites:
        for r in read_tsv(path):
            header = header or list(r)
            if r['guide_check'] == 'not_checked':      # a data problem, reported in step 1
                skipped += 1
                continue
            record, start = pieces.get(r['rrna_record'], (r['rrna_record'], 1))
            where = f'{r["species"]} {r["snorna_id"]} {r["rrna_name"]} {r["position"]}'
            if record not in index:
                die(f'{where}: {record} is not in the alignments')
            joined = start + int(r['position']) - 1
            if joined > len(index[record]):
                die(f'{where}: position is beyond the end of {record}')
            column, model, in_model, base = index[record][joined - 1]
            if base != r['nucleotide']:
                die(f'{where}: the alignment has {base} here, not {r["nucleotide"]}')
            r.update(site_id=f'{r["rrna"]}_{column}', joined_position=joined, alignment_column=column,
                     model_position=model, in_model='yes' if in_model else 'no',
                     reference_position=reference[record].get(column, 'NA'))
            out.append(r)
    if skipped:
        print(f'{skipped} sites skipped: data problems, see the flags of step 1', file=sys.stderr)
    if not out:
        die('no sites to map')

    out.sort(key=lambda r: (r['rrna'], r['alignment_column'], r['species'], r['snorna_id'], r['joined_position']))
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, ['site_id'] + header + NEW, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(out)


if __name__ == '__main__':
    main()
