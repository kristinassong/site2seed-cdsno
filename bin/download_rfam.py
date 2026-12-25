#!/usr/bin/env python3
"""Step 2a. Download all covariance models of one Rfam release (needs internet).

<outdir>/Rfam.cm      every model of the release (from Rfam.cm.gz, about 50 MB)
<outdir>/Rfam.clanin  which families are related (clans), for cmscan

usage: download_rfam.py --release 15.2 --outdir .
"""
import argparse
import gzip
import http.client
import os
import re
import shutil
import sys
import time
import urllib.error
import urllib.request
import zlib

URL = 'https://ftp.ebi.ac.uk/pub/databases/Rfam/{}/{}'
TRIES = 3


def die(msg):
    sys.exit(f'ERROR: {msg}')


def download(url, path):
    """Save a file, unpacked if it is a .gz. The gzip checksum shows if the download is not complete."""
    for attempt in range(1, TRIES + 1):
        try:
            with urllib.request.urlopen(url, timeout=60) as reply, open(path, 'wb') as out:
                size = reply.headers.get('Content-Length')
                if url.endswith('.gz'):
                    with gzip.open(reply) as unpacked:
                        shutil.copyfileobj(unpacked, out, 1 << 20)
                else:
                    shutil.copyfileobj(reply, out)
                    if size and out.tell() != int(size):
                        raise OSError(f'{out.tell()} of {size} bytes received')
            return
        except urllib.error.HTTPError as e:
            if e.code == 404:
                die(f'not found: {url}')
            problem = e
        except (OSError, EOFError, zlib.error, http.client.HTTPException) as e:
            problem = e
        if attempt < TRIES:
            time.sleep(5 * attempt)
    die(f'could not download {url}: {problem}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--release', required=True, help='Rfam release, e.g. 15.2')
    ap.add_argument('--outdir', default='.')
    a = ap.parse_args()
    if not re.fullmatch(r'\d+\.\d+', a.release):
        die(f'the Rfam release must be a number such as 15.2, not {a.release}')
    download(URL.format(a.release, 'Rfam.cm.gz'), os.path.join(a.outdir, 'Rfam.cm'))
    download(URL.format(a.release, 'Rfam.clanin'), os.path.join(a.outdir, 'Rfam.clanin'))


if __name__ == '__main__':
    main()
