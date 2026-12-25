#!/usr/bin/env python3
"""Step 1c (optional, --check_coordinates). Compare every snoRNA with the sequence that NCBI has at its
accession, start, end and strand. Needs internet. Nothing is dropped and the pipeline does not stop.

NCBI allows 3 requests per second (10 with an API key in NCBI_API_KEY), so 1,000 snoRNAs take 6 minutes
or more. Give an earlier output as --previous to look up only the new or changed snoRNAs.

`result`: match; mismatch (`detail` has the number of differences if the lengths are equal);
not_checked (no usable coordinates, or NCBI gave no sequence: see `detail`).

usage: check_coordinates.py --snornas *_snoRNA.validated.tsv [--previous coordinates.tsv] --out coordinates.tsv
"""
import argparse
import csv
import os
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

URL = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'
KEY = ['species', 'snorna_id', 'accession', 'start', 'end', 'strand', 'sequence']
OUT = KEY[:-1] + ['result', 'detail', 'sequence']
TRIES = 5


class Fetcher:
    """Sequence of a region, with the requests spread out to stay within NCBI's limit."""
    def __init__(self):
        self.api_key = os.environ.get('NCBI_API_KEY')
        self.gap = 0.11 if self.api_key else 0.36
        self.lock, self.last = threading.Lock(), 0.0

    def get(self, accession, start, end, strand):
        query = dict(db='nuccore', rettype='fasta', retmode='text', id=accession, seq_start=start, seq_stop=end,
                     strand=1 if strand == '+' else 2)
        if self.api_key:
            query['api_key'] = self.api_key
        for attempt in range(TRIES):
            with self.lock:
                time.sleep(max(0.0, self.last + self.gap - time.monotonic()))
                self.last = time.monotonic()
            try:
                with urllib.request.urlopen(URL + urllib.parse.urlencode(query), timeout=40) as fh:
                    text = fh.read().decode()
                if text.startswith('>'):
                    return ''.join(text.split('\n')[1:]).upper().replace('T', 'U'), None
                error = 'NCBI gave no sequence'
            except urllib.error.HTTPError as e:
                error = f'NCBI error {e.code}'
                if e.code == 400:                  # unknown accession: trying again does not help
                    break
            except OSError as e:
                error = f'NCBI could not be reached ({e})'
            time.sleep(1 + attempt)
        return None, error


def check(r, fetcher):
    if r['usable'] != 'yes' and r['sequence'] == 'NA':
        return 'not_checked', 'no sequence'
    if 'NA' in (r['accession'], r['start'], r['end'], r['strand']) or 'bad_coordinates' in r['data_check']:
        return 'not_checked', 'no usable coordinates'
    found, error = fetcher.get(r['accession'], r['start'], r['end'], r['strand'])
    if error:
        return 'not_checked', error
    if found == r['sequence']:
        return 'match', 'NA'
    if len(found) != len(r['sequence']):
        return 'mismatch', f'NCBI has {len(found)} nt there, the table has {len(r["sequence"])}'
    return 'mismatch', f'{sum(x != y for x, y in zip(found, r["sequence"]))} of {len(found)} nt differ'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--snornas', required=True, nargs='+')
    ap.add_argument('--previous', help='output of an earlier run')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    known = {}
    if a.previous:
        with open(a.previous, newline='') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                if r['result'] != 'not_checked':
                    known[tuple(r[c] for c in KEY)] = r['result'], r['detail']
    rows = []
    for path in a.snornas:
        with open(path, newline='') as fh:
            rows += csv.DictReader(fh, delimiter='\t')

    fetcher = Fetcher()
    todo = [r for r in rows if tuple(r[c] for c in KEY) not in known]
    with ThreadPoolExecutor(4) as pool:
        for r, outcome in zip(todo, pool.map(lambda r: check(r, fetcher), todo)):
            known[tuple(r[c] for c in KEY)] = outcome
    for r in rows:
        r['result'], r['detail'] = known[tuple(r[c] for c in KEY)]
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, OUT, delimiter='\t', extrasaction='ignore', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    count = {k: sum(r['result'] == k for r in rows) for k in ('match', 'mismatch', 'not_checked')}
    print(f'{len(rows)} snoRNAs, {len(todo)} looked up:', ', '.join(f'{v} {k}' for k, v in count.items()), file=sys.stderr)


if __name__ == '__main__':
    main()
