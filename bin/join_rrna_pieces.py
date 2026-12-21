#!/usr/bin/env python3
"""Join rRNAs that are stored as several pieces into one record per species, before cmalign.

Pieces are recognised from the FASTA names:
  <species>_<rRNA>_alpha_rRNA, <species>_<rRNA>_beta_rRNA   -> alpha, then beta  (e.g. T. brucei 28S)
  <species>_<rRNA>_rRNA_fragment_<N>                       -> in order of N      (e.g. Euglena 28S)
All other records are copied unchanged. The joined record is named <species>_<rRNA>_rRNA.

Writes the joined FASTA and a table of where each piece starts in the joined record, so that
site positions given per piece can be converted:  joined position = start + piece position - 1.

usage: join_rrna_pieces.py --fasta LSU.fa --out LSU.joined.fa --pieces LSU.pieces.tsv
"""
import argparse
import re
import sys

PIECE = re.compile(r'^(?P<base>.+?)_(?:(?P<ab>alpha|beta)_rRNA|rRNA_fragment_(?P<n>\d+))$')
ORDER = {'alpha': 0, 'beta': 1}


def read_fasta(path):
    records, name = [], None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                name, _, desc = line[1:].partition(' ')
                records.append([name, desc, []])
            elif name is None:
                sys.exit(f'{path}: sequence before the first FASTA header')
            else:
                records[-1][2].append(line)
    return [(n, d, ''.join(s)) for n, d, s in records]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--fasta', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--pieces', required=True)
    a = ap.parse_args()

    records = read_fasta(a.fasta)
    names = [n for n, _, _ in records]
    if len(names) != len(set(names)):
        sys.exit(f'{a.fasta}: duplicate FASTA names')

    groups, output = {}, []   # output keeps the input order; a group goes where its first piece was
    for name, desc, seq in records:
        m = PIECE.match(name)
        if not m:
            output.append((name, desc, seq))
            continue
        base = m['base']
        key = (0, ORDER[m['ab']]) if m['ab'] else (1, int(m['n']))
        piece = m['ab'] or f"fragment_{m['n']}"
        if base not in groups:
            groups[base] = []
            output.append((base, None, None))
        groups[base].append((key, piece, name, desc, seq))

    with open(a.out, 'w') as out, open(a.pieces, 'w') as tab:
        tab.write('joined_id\tpiece\tpiece_id\tstart\tend\tsource\n')
        for name, desc, seq in output:
            if seq is not None:
                out.write(f'>{name} {desc}'.rstrip() + f'\n{seq}\n')
                continue
            pieces = sorted(groups[name])
            if len({k[0] for k, *_ in pieces}) > 1:
                sys.exit(f'{name}: mixes alpha/beta pieces with numbered fragments')
            if len({k for k, *_ in pieces}) != len(pieces):
                sys.exit(f'{name}: the same piece appears twice')
            joined_id, joined, start = f'{name}_rRNA', [], 1
            for _, piece, piece_id, pdesc, pseq in pieces:
                end = start + len(pseq) - 1
                tab.write(f'{joined_id}\t{piece}\t{piece_id}\t{start}\t{end}\t{pdesc}\n')
                joined.append(pseq)
                start = end + 1
            out.write(f'>{joined_id} joined from {len(pieces)} pieces\n{"".join(joined)}\n')


if __name__ == '__main__':
    main()
