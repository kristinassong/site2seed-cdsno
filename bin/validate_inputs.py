#!/usr/bin/env python3
"""Step 1. Check one species' Nm site and snoRNA tables (standard format, see data/README.md).

Stops with an error when a table cannot be used (missing column, duplicate snoRNA, wrong species,
invalid sequence, box position outside the sequence). Site rows with a data error go to
<prefix>.rejected.tsv with the reason; rows of other modifications are skipped and counted.
All other rows are kept: problems with the guide are flagged in `guide_check`, problems with the
boxes in `box_check`, never dropped.

Given values always win: they are checked and flagged, never replaced.

Boxes: a given box position is used as it is and checked against the motif (C: RUGAUGA starting at
the given position, D and D': CUGA). Box C or D without a position is searched for near the 5' or 3'
end.
  box_check  ok, or the problems: c_weak, d_weak, dp_weak (2 mismatches to the motif),
             no_c, no_d, dp_mismatch (more than 2), box_order (boxes not in the order C, D', C', D)
  box_note   c_found, d_found: the position was searched for, not given

Guides: if the site's `guide` is given, the +5 duplex is looked for only inside it. Otherwise a
duplex may lie in any of the snoRNA's given guides (`guide_d_prime`, `guide_d`), or elsewhere next to
a box that has no given guide (D' or D, the annotated box nearest to the +5 position). A given
`guide_box` allows only duplexes in that box's guide, or next to that box if it has no given guide.
  guide_agrees     yes: the duplex lies in a given guide; other_box: it lies next to a box with no given
                   guide; no: no duplex where it is allowed (guide_check no_guide); not_in_snorna: the
                   site's guide is not in the snoRNA, so all of it was searched; NA: no guide given
  other_guide,     only when guide_agrees is no: the best duplex elsewhere in the snoRNA and its check,
  other_guide_check  for review; it is not used
  found_box        the site's guide_box if given; else D or D' from the guide column holding the
                   duplex; else the annotated box nearest to the +5 position (found_box_from says which)
  box_agrees       whether a given box (guide_box or guide column) is the box at the +5 position

The +5 rule: the methylated rRNA nucleotide pairs with the snoRNA nucleotide 5 positions upstream
of box D or D'. `guide_check` is the outcome:
  pass            >= 9 paired bases and a box at +5 with at most 1 mismatch to CUGA
  degenerate_box  >= 9 paired bases, but the box has 2 mismatches
  adjacent_site   fails itself, but the same snoRNA passes at a site 1-2 nt away
  shifted         fails itself, but a position within 10 nt passes (see suggested_position)
  weak            only 7-8 paired bases, with a box (at most 2 mismatches)
  no_guide        none of these
"""
import argparse
import csv
import re
import sys

PAIRS = {('A', 'U'), ('U', 'A'), ('G', 'C'), ('C', 'G'), ('G', 'U'), ('U', 'G')}
WC = PAIRS - {('G', 'U'), ('U', 'G')}
MIN_PAIRED, MIN_WEAK = 9, 7
SHIFT_RANGE = 10
MISSING = {'', 'NA', 'N/A', 'None', None}

# standard columns; other columns in the tables are ignored
SITE_COLUMNS = ['species', 'snorna_id', 'rrna_name', 'position', 'nucleotide', 'modification',
                'guide', 'guide_box', 'method', 'reference']
SNORNA_COLUMNS = ['species', 'snorna_id', 'sequence', 'name', 'box_c', 'box_d_prime', 'box_c_prime', 'box_d',
                  'guide_d_prime', 'guide_d', 'rfam_id', 'rfam_family', 'clan_id', 'accession', 'start', 'end', 'strand', 'reference']
SITE_REQUIRED = SITE_COLUMNS[:6]
SNORNA_REQUIRED = SNORNA_COLUMNS[:3]
BOXES = ['box_c', 'box_d_prime', 'box_c_prime', 'box_d']
SITE_OUT = ['species', 'snorna_id', 'rrna', 'rrna_name', 'rrna_record', 'position', 'nucleotide',
            'modification', 'guide_box', 'guide', 'method', 'reference',
            'guide_check', 'found_box', 'found_box_from', 'found_guide', 'guide_start', 'guide_end', 'paired',
            'mismatches', 'box_seq', 'box_agrees', 'guide_agrees', 'other_guide', 'other_guide_check',
            'suggested_position']
SNORNA_OUT = SNORNA_COLUMNS + ['box_check', 'box_note']
MOTIF_C, MOTIF_D = ('AG', 'U', 'G', 'A', 'U', 'G', 'A'), ('C', 'U', 'G', 'A')


def die(msg):
    sys.exit(f'ERROR: {msg}')


def rna(s):
    return s.upper().replace('T', 'U')


def read_table(path, columns, required):
    """Rows as dicts with the standard columns; missing optional columns and empty values become 'NA'."""
    with open(path, newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        header = reader.fieldnames or []
        absent = [c for c in required if c not in header]
        if absent:
            die(f'{path}: missing column {", ".join(absent)} (required: {", ".join(required)}; '
                'see data/README.md for the format)')
        rows = []
        for n, r in enumerate(reader, 2):
            if None in r or None in r.values():
                die(f'{path} line {n}: number of fields differs from the header')
            row = {}
            for c in columns:
                v = r[c].strip() if c in header else ''
                row[c] = 'NA' if v in MISSING else v
            gaps = [c for c in required if row[c] == 'NA']
            if gaps:
                die(f'{path} line {n}: empty value for {", ".join(gaps)}')
            rows.append(row)
    if not rows:
        die(f'{path}: no rows')
    return rows


def read_fasta(path):
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith('>'):
                name = line[1:].split()[0]
                if name in seqs:
                    die(f'{path}: duplicate record {name}')
                seqs[name] = []
            elif line:
                if name is None:
                    die(f'{path}: sequence before the first header')
                seqs[name].append(line)
    return {k: rna(''.join(v)) for k, v in seqs.items()}


def record_name(species, rrna_name):
    """FASTA name of an rRNA as it is called in the site table (18S, 28S_alpha, LSU_frag7, ...)."""
    m = re.fullmatch(r'LSU_frag(?:ment_)?(\d+)', rrna_name)
    if m:
        return f'{species}_28S_rRNA_fragment_{m[1]}'
    return f'{species}_{rrna_name}_rRNA'


def box_mismatches(s):
    return sum(x != y for x, y in zip(s, 'CUGA')) + 4 - len(s)


def mismatches(s, motif):
    return sum(c not in m for c, m in zip(s, motif)) + len(motif) - len(s[:len(motif)])


def check_boxes(r):
    """Box positions (0-based, None if absent) and the box_check flags of one snoRNA."""
    seq, flags, notes, pos = r['sequence'], [], [], {}
    for c in BOXES:
        if r[c] == 'NA':
            pos[c] = None
            continue
        if not r[c].isdigit() or not 1 <= int(r[c]) <= len(seq) - 3:
            die(f'{r["snorna_id"]}: {c} must be a position in the sequence (1-{len(seq) - 3}), not {r[c]}')
        pos[c] = int(r[c]) - 1
    if pos['box_d'] is None:
        pos['box_d'] = min(range(max(0, len(seq) - 25), len(seq) - 3),
                           key=lambda i: (mismatches(seq[i:], MOTIF_D) + 0.05 * (len(seq) - 4 - i), i))
        notes.append('d_found')
    d = pos['box_d']
    if pos['box_c'] is None:
        pos['box_c'] = min(range(0, max(1, min(30, d - 7))),
                           key=lambda i: (mismatches(seq[i:], MOTIF_C) + 0.02 * i, i))
        notes.append('c_found')
    for c, motif, name in (('box_c', MOTIF_C, 'c'), ('box_d', MOTIF_D, 'd'), ('box_d_prime', MOTIF_D, 'dp')):
        if pos[c] is None:
            continue
        mm = mismatches(seq[pos[c]:], motif)
        if mm == 2:
            flags.append(f'{name}_weak')
        elif mm > 2:
            flags.append({'c': 'no_c', 'd': 'no_d', 'dp': 'dp_mismatch'}[name])
    order = [pos[c] for c in BOXES if pos[c] is not None]
    if order != sorted(order):
        flags.append('box_order')
    r['box_check'] = ','.join(flags) or 'ok'
    r['box_note'] = ','.join(notes) or 'NA'
    for c in BOXES:
        r[c] = 'NA' if pos[c] is None else str(pos[c] + 1)
    return pos


def guide_spans(sno, guides):
    """(start, end, box) of every given (guide, box) in the snoRNA, 0-based, end exclusive."""
    return [(m.start(), m.start() + len(g), box) for g, box in guides for m in re.finditer(f'(?={g})', sno)]


def column_guides(sno):
    return [(g, box) for col, box in (('guide_d_prime', "D'"), ('guide_d', 'D')) if sno[col] != 'NA'
            for g in sno[col].split(',')]


def allowed(site, sno, boxes):
    """The rule saying where the duplex of one site may lie, and the spans of the given guides."""
    seq = sno['sequence']
    if site['guide'] != 'NA':
        spans = guide_spans(seq, [(site['guide'], site['guide_box'] if site['guide_box'] != 'NA' else None)])
        if spans:
            return (lambda g: any(overlaps(g, s) for s in spans)), spans
    spans = guide_spans(seq, column_guides(sno))
    by_box = {box: [s for s in spans if s[2] == box] for box in ("D'", 'D')}

    def ok(g):
        inside = [s[2] for s in spans if overlaps(g, s)]
        if inside:                                 # in a given guide: allowed, if it is the given guide_box's
            return site['guide_box'] == 'NA' or site['guide_box'] in inside
        box = box_at(g, boxes)                     # elsewhere: only next to a box without a given guide
        return not by_box[box] and site['guide_box'] in ('NA', box)
    return ok, spans


def find_guide(sno, rr, pos, ok=None):
    """Best duplex in which a snoRNA nucleotide i pairs with rRNA position pos (1-based).
    With `ok`, only duplexes for which ok(duplex) is true are considered.

    The box would start at i+5. The duplex may extend 4 nt towards the box and any length away
    from it, with G-U pairs and one internal mismatch. (Same search as seed_cluster.py.)"""
    s0, best, size = pos - 1, None, len(sno)
    for i in range(size - 8):                     # leave room for the 4-nt box
        if (sno[i], rr[s0]) not in PAIRS:
            continue
        up, mm, k, wc = 0, 0, 1, (sno[i], rr[s0]) in WC
        while i - k >= 0 and s0 + k < len(rr):
            p = (sno[i - k], rr[s0 + k])
            if p in PAIRS:
                up = k
                wc += p in WC
            elif mm == 0 and i - k - 1 >= 0 and s0 + k + 1 < len(rr) and \
                    (sno[i - k - 1], rr[s0 + k + 1]) in PAIRS:
                mm = 1
            else:
                break
            k += 1
        dn = 0
        for k in range(1, 5):
            if s0 - k >= 0 and (sno[i + k], rr[s0 - k]) in PAIRS:
                dn = k
                wc += (sno[i + k], rr[s0 - k]) in WC
            else:
                break
        paired = up + dn + 1 - mm
        if paired < MIN_WEAK:
            continue
        if ok is not None and not ok(dict(i=i, start=i - up, end=i + dn)):
            continue
        box = sno[i + 5:i + 9]
        bmm = box_mismatches(box)
        score = paired + mm + 0.5 * wc - 1.5 * mm + {0: 4, 1: 2, 2: -1}.get(bmm, -5)
        if best is None or score > best['score']:
            best = dict(score=score, i=i, start=i - up, end=i + dn, paired=paired, mm=mm, box=box, box_mm=bmm)
    return best


def verdict(g):
    if g is None or g['box_mm'] > 2:
        return 'no_guide'
    if g['paired'] < MIN_PAIRED:
        return 'weak'
    return 'pass' if g['box_mm'] <= 1 else 'degenerate_box'


def box_at(g, boxes):
    """The box at the +5 position of a duplex: the nearer of the annotated D' and D. Without D', D if
    the +5 position is within 15 nt before box D, else D' (box C' and a guide fit between D' and D)."""
    at = g['i'] + 5
    if boxes['box_d_prime'] is not None:
        return "D'" if abs(at - boxes['box_d_prime']) < abs(at - boxes['box_d']) else 'D'
    return 'D' if at > boxes['box_d'] - 15 else "D'"


def overlaps(g, span):
    return span[0] <= g['end'] and span[1] > g['start']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--species', required=True)
    ap.add_argument('--sites', required=True)
    ap.add_argument('--snornas', required=True)
    ap.add_argument('--rrna', required=True, nargs='+', metavar='NAME=FASTA', help='e.g. SSU=SSU.fa LSU=LSU.fa')
    ap.add_argument('--out-prefix', required=True)
    a = ap.parse_args()

    # rRNAs of this species
    rrnas = {}                                     # FASTA name -> (SSU/LSU/5.8S, sequence)
    for item in a.rrna:
        name, _, path = item.partition('=')
        mine = {k: s for k, s in read_fasta(path).items() if k.startswith(a.species + '_')}
        if not mine:
            die(f'{path}: no record for {a.species} (names must start with "{a.species}_")')
        for k, s in mine.items():
            bad = set(s) - set('ACGUNRYSWKMBDHV')
            if bad:
                die(f'{path}: {k} contains {"".join(sorted(bad))}')
            rrnas[k] = (name, s)

    # snoRNA table
    snornas, boxes = {}, {}
    for r in read_table(a.snornas, SNORNA_COLUMNS, SNORNA_REQUIRED):
        if r['species'] != a.species:
            die(f'{a.snornas}: species is {r["species"]}, expected {a.species}')
        if r['snorna_id'] in snornas:
            die(f'{a.snornas}: {r["snorna_id"]} is listed twice')
        r['sequence'] = rna(r['sequence'])
        bad = set(r['sequence']) - set('ACGU')
        if bad:
            die(f'{a.snornas}: sequence of {r["snorna_id"]} contains {"".join(sorted(bad))}')
        for col in ('guide_d_prime', 'guide_d'):
            r[col] = 'NA' if r[col] == 'NA' else rna(r[col]).replace(' ', '')
        if r['name'] == 'NA':
            r['name'] = r['snorna_id']
        boxes[r['snorna_id']] = check_boxes(r)
        snornas[r['snorna_id']] = r

    # site table: data errors are rejected, everything else is kept
    kept, rejected, seen, other = [], [], set(), 0
    for r in read_table(a.sites, SITE_COLUMNS, SITE_REQUIRED):
        if r['species'] != a.species:
            die(f'{a.sites}: species is {r["species"]}, expected {a.species}')
        if r['modification'].lower() != 'nm':
            other += 1
            continue
        if r['guide_box'] not in ('D', "D'", 'NA'):
            die(f"{a.sites}: guide_box must be D, D' or empty, not {r['guide_box']}")
        r['nucleotide'] = rna(r['nucleotide'])
        r['guide'] = r['guide'] if r['guide'] == 'NA' else rna(r['guide'])
        r['rrna_record'] = record_name(a.species, r['rrna_name'])
        r['rrna'], seq = rrnas.get(r['rrna_record'], ('NA', ''))
        key = (r['snorna_id'], r['rrna_name'], r['position'])
        reason = None
        if r['snorna_id'] not in snornas:
            reason = 'snoRNA is not in the snoRNA table'
        elif not seq:
            reason = f'no rRNA record named {r["rrna_record"]}'
        elif not r['position'].isdigit() or not 1 <= int(r['position']) <= len(seq):
            reason = f'position is not within the rRNA (1-{len(seq)})'
        elif seq[int(r['position']) - 1] != r['nucleotide']:
            reason = f'rRNA has {seq[int(r["position"]) - 1]} at this position, not {r["nucleotide"]}'
        elif key in seen:
            reason = 'duplicate row'
        seen.add(key)
        if reason:
            rejected.append({**r, 'reason': reason})
        else:
            kept.append(r)

    # +5 rule
    found, ok_of = {}, {}
    for r in kept:
        sno, seq, pos = snornas[r['snorna_id']]['sequence'], rrnas[r['rrna_record']][1], int(r['position'])
        ok, spans = allowed(r, snornas[r['snorna_id']], boxes[r['snorna_id']])
        ok_of[id(r)] = ok
        given = r['guide'] != 'NA' or r['guide_box'] != 'NA' or column_guides(snornas[r['snorna_id']])
        g = find_guide(sno, seq, pos, ok if given else None)
        r['guide_check'] = verdict(g)
        found[(r['snorna_id'], r['rrna_record'], pos)] = r['guide_check']
        r['suggested_position'] = r['other_guide'] = r['other_guide_check'] = 'NA'
        if r['guide'] != 'NA' and not guide_spans(sno, [(r['guide'], None)]):
            r['guide_agrees'] = 'not_in_snorna'
        elif not given:
            r['guide_agrees'] = 'NA'
        elif r['guide_check'] == 'no_guide':
            r['guide_agrees'] = 'no'
        else:
            r['guide_agrees'] = 'yes' if any(overlaps(g, s) for s in spans) else 'other_box'
        if r['guide_agrees'] == 'no':
            other = find_guide(sno, seq, pos)
            if verdict(other) != 'no_guide':
                r['other_guide'] = f"{sno[other['start']:other['end'] + 1]} ({other['start'] + 1}-{other['end'] + 1})"
                r['other_guide_check'] = verdict(other)
        if g is None:
            for c in ('found_box', 'found_box_from', 'found_guide', 'guide_start', 'guide_end', 'paired',
                      'mismatches', 'box_seq'):
                r[c] = 'NA'
            r['box_agrees'] = 'NA'
            continue
        at = box_at(g, boxes[r['snorna_id']])
        label = next((s[2] for s in spans if s[2] and overlaps(g, s)), None)
        if r['guide_box'] != 'NA':
            r['found_box'], r['found_box_from'] = r['guide_box'], 'guide_box'
        elif label:
            r['found_box'], r['found_box_from'] = label, 'guide_column'
        else:
            r['found_box'], r['found_box_from'] = at, 'box_position'
        r['box_agrees'] = 'NA' if r['found_box_from'] == 'box_position' else 'yes' if r['found_box'] == at else 'no'
        r['found_guide'] = sno[g['start']:g['end'] + 1]
        r.update(guide_start=g['start'] + 1, guide_end=g['end'] + 1, paired=g['paired'], mismatches=g['mm'],
                 box_seq=g['box'])

    for r in kept:
        if r['guide_check'] in ('pass', 'degenerate_box'):
            continue
        sno, (_, seq), pos = snornas[r['snorna_id']]['sequence'], rrnas[r['rrna_record']], int(r['position'])
        if any(found.get((r['snorna_id'], r['rrna_record'], pos + d)) in ('pass', 'degenerate_box')
               for d in (-2, -1, 1, 2)):
            r['guide_check'] = 'adjacent_site'
            continue
        options = []
        for d in range(-SHIFT_RANGE, SHIFT_RANGE + 1):
            if d and 1 <= pos + d <= len(seq):
                g = find_guide(sno, seq, pos + d, ok_of[id(r)])
                if verdict(g) == 'pass':
                    options.append((g['score'], -abs(d), pos + d))
        if options:
            r['guide_check'] = 'shifted'
            r['suggested_position'] = max(options)[2]

    def write(path, columns, rows):
        with open(path, 'w', newline='') as fh:
            w = csv.DictWriter(fh, columns, delimiter='\t', extrasaction='ignore', lineterminator='\n')
            w.writeheader()
            w.writerows(rows)

    p = a.out_prefix
    write(f'{p}.sites.tsv', SITE_OUT, kept)
    write(f'{p}.snornas.tsv', SNORNA_OUT, snornas.values())
    write(f'{p}.rejected.tsv', SITE_OUT[:SITE_OUT.index('guide_check')] + ['reason'], rejected)
    checks = ['pass', 'degenerate_box', 'adjacent_site', 'shifted', 'weak', 'no_guide']
    count = {c: sum(r['guide_check'] == c for r in kept) for c in checks}
    box_ok = sum(r['box_check'] == 'ok' for r in snornas.values())
    write(f'{p}.summary.tsv', ['species', 'snornas', 'boxes_ok', 'box_problems', 'sites', 'rejected',
                               'other_modifications'] + checks,
          [dict(species=a.species, snornas=len(snornas), boxes_ok=box_ok,
                box_problems=len(snornas) - box_ok, sites=len(kept), rejected=len(rejected),
                other_modifications=other, **count)])
    if not kept:
        die(f'{a.sites}: every site was rejected (see {p}.rejected.tsv)')


if __name__ == '__main__':
    main()
