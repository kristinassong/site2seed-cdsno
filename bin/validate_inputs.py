#!/usr/bin/env python3
"""Step 1. Check one species' Nm site and snoRNA tables (standard format, see data/README.md).

Nothing is dropped: every snoRNA and every Nm site stays in the output, and problems are flagged.
The run stops only if a table or FASTA file cannot be read, a required column is missing, or an rRNA
sequence is missing.

Outputs
  <prefix>_modifications.validated.tsv, <prefix>_snoRNA.validated.tsv   all rows, with the checks below as extra columns
  <prefix>_flags.tsv     one line per problem or note, in words, for review
  <prefix>_summary.tsv   counts

data_check (both tables): ok, or the problems with the values given, separated by commas
  snoRNA table  missing_<column>, wrong_species, duplicate_id (each repeat of an ID; the first row is
                used), bad_sequence (letters other than A, C, G, U/T), bad_coordinates (not numbers, or
                strand not + or -), length_mismatch (start-end does not fit the sequence length),
                bad_<box> (not a position in the sequence; the box is searched for or left out),
                guide_not_in_sequence (that guide is ignored)
  site table    missing_<column>, wrong_species, unknown_snorna (not in the snoRNA table, or its row there
                cannot be used), bad_position, nucleotide_mismatch, duplicate_row (each repeat),
                guide_not_in_sequence, bad_guide_box (the value is ignored)
data_note (snoRNA table): no_site (no row in the site table), same_sequence (as another snoRNA),
                unusual_length (under 60 or over 200 nt: may be cut off, or include extra sequence), or NA

Rows whose data problem makes the check impossible have guide_check not_checked (sites) or usable no
(snoRNAs); the later steps skip them.

Given values always win: they are checked and flagged, never replaced.

Boxes: a given box position is used as it is and checked against the motif (C: RUGAUGA starting at
the given position, D and D': CUGA). Box C or D without a position is searched for near the 5' or 3'
end. Box C is only accepted with at most 2 mismatches and before the first guide; if there is none, box_c
stays NA (often a sequence that is cut off at its 5' end). box_d_prime may list several positions, separated by commas, when D' guides end at different boxes;
all are checked, and the first is the preferred one (step 5 aligns on it).
  box_check  ok, or the problems: c_weak, d_weak, dp_weak (2 mismatches to the motif),
             no_c, no_d, dp_mismatch (more than 2), box_order (boxes not in the order C, D', C', D)
  box_note   c_found, d_found: the position was searched for, not given
             guide_not_at_box: a guide in guide_d_prime or guide_d does not end right before its box

The +5 rule: the methylated rRNA nucleotide pairs with the snoRNA nucleotide 5 positions upstream
of box D or D'. Some guides methylate the next nucleotide instead: the +6 position. This is accepted only
next to a given box, with >= 9 paired bases, and if the site does not fit at +5 (see plus_6).

Sites with a given `guide`: the guide ends right before its box, so its 5th nucleotide from the end is
the +5 position. If that nucleotide pairs with the site, the guide is used as given, however good the
rest of the pairing is and whatever the box looks like. A duplex is searched for inside the guide only
if that nucleotide does not pair, or if no given box follows the guide and the search finds a better one.

Sites without a given `guide`: the best duplex is searched for. It may lie in any of the snoRNA's given guides (`guide_d_prime`, `guide_d`), or elsewhere next to
a box that has no given guide (D' or D, the annotated box nearest to the +5 position). A given
`guide_box` allows only duplexes in that box's guide, or next to that box if it has no given guide.
  guide_agrees     yes: the duplex lies in a given guide; other_box: it lies next to a box with no given
                   guide; no: no duplex where it is allowed (guide_check no_guide); NA: no guide given
  box_distance     how many nt upstream of the box the nucleotide paired with the site lies: 5 if the rule
                   is met. For sites without a guide at a box, it is measured on the best duplex (>= 7
                   paired bases) up to 15 nt before a box; NA if there is none
  distance_box     the box it is measured to, with its position: D, D' or, if neither is annotated there,
                   an unannotated CUGA-like sequence
  other_guide,     only when guide_agrees is no: the best duplex elsewhere in the snoRNA and its check,
  other_guide_check  for review; it is not used
  found_box        the site's guide_box if given; else D or D' from the guide column holding the
                   duplex; else the annotated box nearest to the +5 position (found_box_from says which)
  box_agrees       whether a given box (guide_box or guide column) is the box at the +5 position

`guide_check` describes how the snoRNA pairs with the site. It does not judge the link: every listed link
is kept and used ("paired bases" are in one duplex with at most 1 mismatch):
  plus_5              >= 9 paired bases and a box at +5 with at most 1 mismatch to CUGA
  plus_5_unusual_box  >= 9 paired bases at +5, and the box has 2 mismatches, or more if its position is given
  plus_6              >= 9 paired bases with the site at +6 of a given box, and no such duplex at +5
  adjacent_site       the same snoRNA pairs at +5 with a listed site 1-2 nt away
  short_pairing       given guide: the site is paired at +5, but the duplex is shorter or the box is not a
                      given one; no given guide: only 7-8 paired bases, with a box
  other_distance      the site is paired at another distance from a box (see box_distance)
  other_box           the site is paired at +5 of a box that is not annotated (see distance_box)
  not_found           no pairing of >= 7 bases found near a box
  not_checked         the row has a data problem (see data_check)
nearby_position (other_distance, other_box and not_found only): a position within 10 nt that pairs at +5.
For information: the listed position is the one used.
`usable` says whether the later steps can use the row: no only if it has a data problem.
"""
import argparse
import csv
import re
import sys

PAIRS = {('A', 'U'), ('U', 'A'), ('G', 'C'), ('C', 'G'), ('G', 'U'), ('U', 'G')}
WC = PAIRS - {('G', 'U'), ('U', 'G')}
MIN_PAIRED, MIN_WEAK = 9, 7
SHIFT_RANGE = 10
CLEAR = {'pass', 'degenerate_box'}
WORDS = {'pass': 'plus_5', 'degenerate_box': 'plus_5_unusual_box', 'weak': 'short_pairing'}   # names in the output
MISSING = {'', 'NA', 'N/A', 'None', None}

# standard columns; other columns in the tables are ignored
SITE_COLUMNS = ['species', 'snorna_id', 'rrna', 'position', 'nucleotide', 'modification',
                'guide', 'guide_box', 'reference']
SNORNA_COLUMNS = ['species', 'snorna_id', 'sequence', 'name', 'box_c', 'box_d_prime', 'box_c_prime', 'box_d',
                  'guide_d_prime', 'guide_d', 'accession', 'start', 'end', 'strand', 'reference']
SITE_REQUIRED = SITE_COLUMNS[:6]
SNORNA_REQUIRED = SNORNA_COLUMNS[:3] + ['accession', 'start', 'end', 'strand']
BOXES = ['box_c', 'box_d_prime', 'box_c_prime', 'box_d']
MAX_DISTANCE = 5 + SHIFT_RANGE
MIN_GUIDE = 10                                     # a box C that was searched for cannot be in the last 10 nt of a guide
MIN_LENGTH = 40                                    # shorter sequences cannot hold boxes C and D and a guide
USUAL_LENGTH = (60, 200)          # snoRNAs outside this range get the note unusual_length
SITE_OUT = ['species', 'snorna_id', 'rrna', 'rrna_name', 'rrna_record', 'position', 'nucleotide',
            'modification', 'guide_box', 'guide', 'reference',
            'data_check', 'usable', 'guide_check', 'box_distance', 'distance_box', 'found_box', 'found_box_from', 'found_guide', 'guide_start', 'guide_end', 'paired',
            'mismatches', 'box_seq', 'box_agrees', 'guide_agrees', 'other_guide', 'other_guide_check',
            'nearby_position']
SNORNA_OUT = SNORNA_COLUMNS + ['data_check', 'data_note', 'usable', 'box_check', 'box_note']
FLAGS_OUT = ['species', 'table', 'snorna_id', 'site', 'check', 'detail']
BOX_WORDS = {'c_weak': 'box C has 2 mismatches to RUGAUGA', 'no_c': 'no box C: more than 2 mismatches to RUGAUGA, or not given and not found',
             'd_weak': 'box D has 2 mismatches to CUGA', 'no_d': 'no box D: more than 2 mismatches to CUGA',
             'dp_weak': "box D' has 2 mismatches to CUGA", 'dp_mismatch': "box D' has more than 2 mismatches to CUGA",
             'box_order': "the boxes are not in the order C, D', C', D",
             'c_found': 'box C was not given; its position was searched for',
             'd_found': 'box D was not given; its position was searched for',
             'guide_not_at_box': 'a given guide does not end right before its box'}
MOTIF_C, MOTIF_D = ('AG', 'U', 'G', 'A', 'U', 'G', 'A'), ('C', 'U', 'G', 'A')


def die(msg):
    sys.exit(f'ERROR: {msg}')


def rna(s):
    return s.upper().replace('T', 'U')


def read_table(path, columns, required):
    """Rows as dicts with the standard columns; missing optional columns and empty values become 'NA'.
    Empty required values are flagged in r['problems']."""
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
            row['problems'] = [(f'missing_{c}', f'{c} is empty') for c in required if row[c] == 'NA']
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


def search_box_c(seq, first_box):
    """Best start of box C (0-based), or None. first_box is the first box with a guide in front of it: box C must
    end before the last MIN_GUIDE nt of that guide, and have at most 2 mismatches."""
    starts = [i for i in range(min(30, first_box - MIN_GUIDE - 7 + 1)) if mismatches(seq[i:], MOTIF_C) <= 2]
    return min(starts, key=lambda i: (mismatches(seq[i:], MOTIF_C) + 0.02 * i, i), default=None)


def check_boxes(r, guided=()):
    """Box positions (0-based, None if absent) and the box_check flags of one snoRNA. guided: starts of the boxes at
    which a guide was placed; they limit where box C can be."""
    seq, flags, notes, pos = r['sequence'], [], [], {'given': set()}
    for c in BOXES:
        if r[c] == 'NA':
            pos[c] = None
            continue
        # box D' may list several boxes (two D' guides ending at different boxes), the preferred one first
        values = r[c].replace(' ', '').split(',') if c == 'box_d_prime' else [r[c]]
        good = [v for v in values if v.isdigit() and 1 <= int(v) <= len(seq) - 3]
        if good != values:
            r['problems'].append((f'bad_{c}', f'{c} must be a position in the sequence (1-{len(seq) - 3}), not {r[c]}'))
            values = good
        if not values:
            pos[c] = None
            continue
        pos[c] = int(values[0]) - 1
        if c in ('box_d_prime', 'box_d'):
            pos['given'].update(int(v) - 1 for v in values)
        if c == 'box_d_prime':
            pos['d_primes'] = [int(v) - 1 for v in values]
    pos.setdefault('d_primes', [])
    if pos['box_d'] is None:
        pos['box_d'] = min(range(max(0, len(seq) - 25), len(seq) - 3),
                           key=lambda i: (mismatches(seq[i:], MOTIF_D) + 0.05 * (len(seq) - 4 - i), i))
        notes.append('d_found')
    d = pos['box_d']
    if pos['box_c'] is None:
        pos['box_c'] = search_box_c(seq, min([d, *pos['d_primes'], *guided]))
        if pos['box_c'] is None:
            flags.append('no_c')
        else:
            notes.append('c_found')
    checks = [(pos['box_c'], MOTIF_C, 'c'), (pos['box_d'], MOTIF_D, 'd')] + [(p, MOTIF_D, 'dp') for p in pos['d_primes']]
    for p, motif, name in checks:
        if p is None:
            continue
        mm = mismatches(seq[p:], motif)
        flag = f'{name}_weak' if mm == 2 else {'c': 'no_c', 'd': 'no_d', 'dp': 'dp_mismatch'}[name] if mm > 2 else None
        if flag and flag not in flags:
            flags.append(flag)
    # every D' box must lie between box C and box C' (or D)
    order = [p for p in (pos['box_c'], *sorted(pos['d_primes']), pos['box_c_prime'], pos['box_d']) if p is not None]
    if order != sorted(order):
        flags.append('box_order')
    for guide, box in column_guides(r):
        ends = {end for _, end, _ in guide_spans(seq, [(guide, box)])}
        starts = pos['d_primes'] if box == "D'" else [pos['box_d']] if 'd_found' not in notes else []
        if starts and not ends & set(starts) and 'guide_not_at_box' not in notes:
            notes.append('guide_not_at_box')
    r['box_check'] = ','.join(flags) or 'ok'
    r['box_note'] = ','.join(notes) or 'NA'
    for c in BOXES:
        r[c] = 'NA' if pos[c] is None else str(pos[c] + 1)
    if len(pos['d_primes']) > 1:
        r['box_d_prime'] = ','.join(str(p + 1) for p in pos['d_primes'])
    return pos


def guide_spans(sno, guides):
    """(start, end, box) of every given (guide, box) in the snoRNA, 0-based, end exclusive."""
    return [(m.start(), m.start() + len(g), box) for g, box in guides for m in re.finditer(f'(?={g})', sno)]


def column_guides(sno, missing=False):
    """The (guide, box) pairs of the guide columns that are in the snoRNA (with missing: that are not)."""
    return [(g, box) for col, box in (('guide_d_prime', "D'"), ('guide_d', 'D')) if sno[col] != 'NA'
            for g in sno[col].split(',') if (g not in sno['sequence']) == missing]


def allowed(site, sno, boxes):
    """The rule saying where the duplex of one site may lie, and the spans of the given guides."""
    seq = sno['sequence']
    if site['guide'] != 'NA':
        spans = guide_spans(seq, [(site['guide'], site['guide_box'] if site['guide_box'] != 'NA' else None)])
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


def given_guide(sno, rr, pos, spans, given):
    """The duplex of a given guide, which ends right before its box: its 5th nucleotide from the end must
    pair with rRNA position pos (1-based), else None. It covers the whole guide, and more if the pairing
    goes on beyond it, so that all of it is hidden in step 4."""
    best = None
    for start, end, _ in spans:
        i = end - 5
        if i < start or (sno[i], rr[pos - 1]) not in PAIRS:
            continue
        core = find_guide(sno, rr, pos, given=given, at=i)     # its longest part with at most 1 mismatch
        start = min(start, core['start']) if core else start
        pairs = [0 <= pos - 1 + i - k < len(rr) and (sno[k], rr[pos - 1 + i - k]) in PAIRS for k in range(start, end)]
        box = sno[end:end + 4]
        g = dict(i=i, start=start, end=end - 1, paired=sum(pairs), mm=len(pairs) - sum(pairs), box=box,
                 box_mm=box_mismatches(box), given_box=end in given, core=core['paired'] if core else 0)
        key = (g['given_box'], g['paired'])
        if best is None or key > best[0]:
            best = key, g
    return best and best[1]


def find_guide(sno, rr, pos, ok=None, given=(), at=None):
    """Best duplex in which a snoRNA nucleotide i pairs with rRNA position pos (1-based).
    With `ok`, only duplexes for which ok(duplex) is true are considered; with `at`, only i = at.
    `given` holds the starts of the given D and D' boxes: these are boxes whatever their sequence.

    The box would start at i+5. The duplex may extend 4 nt towards the box and any length away
    from it, with G-U pairs and one internal mismatch. (Same search as seed_cluster.py.)"""
    s0, best, size = pos - 1, None, len(sno)
    for i in range(size - 8) if at is None else [at]:        # leave room for the 4-nt box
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
        is_given = i + 5 in given
        score = paired + mm + 0.5 * wc - 1.5 * mm + {0: 4, 1: 2, 2: -1}.get(bmm, -1 if is_given else -5)
        if best is None or score > best['score']:
            best = dict(score=score, i=i, start=i - up, end=i + dn, paired=paired, mm=mm, box=box, box_mm=bmm,
                        given_box=is_given, core=paired)
    return best


def plus_six(sno, rr, pos, ok, given):
    """Best duplex with rRNA position pos (1-based) at +6 of a given box, or None."""
    options = [g for g in (find_guide(sno, rr, pos, ok, given, at=b - 6) for b in given if b >= 6)
               if g and g['core'] >= MIN_PAIRED]
    return max(options, key=lambda g: g['score'], default=None)


def end_at_box(g, sno, given):
    """Let a duplex found at another register than +5 end at the given box next to it."""
    box = min((b for b in given if abs(b - g['i'] - 5) <= 2), key=lambda b: abs(b - g['i'] - 5), default=None)
    if box is not None:
        g.update(end=box - 1, box=sno[box:box + 4])


def verdict(g):
    if g is None or g['box_mm'] > 2 and not g['given_box']:
        return 'no_guide'
    if g['core'] < MIN_PAIRED:
        return 'weak'
    return 'pass' if g['box_mm'] <= 1 else 'degenerate_box'


def box_at(g, boxes):
    """The box at the +5 position of a duplex: the nearest of the annotated D' boxes and D. Without D', D if
    the +5 position is within 15 nt before box D, else D' (box C' and a guide fit between D' and D)."""
    at = g['i'] + 5
    if boxes['d_primes']:
        return "D'" if min(abs(at - p) for p in boxes['d_primes']) < abs(at - boxes['box_d']) else 'D'
    return 'D' if at > boxes['box_d'] - 15 else "D'"


def box_distance(sno, rr, pos, boxes, prefer):
    """(distance, box) for a site whose guide does not fit a box: how far upstream of a box the nucleotide
    paired with rRNA position pos (1-based) lies, in the longest duplex (at most 1 mismatch) before that box.
    The site's guide_box (`prefer`) is preferred; without one, the annotated boxes to CUGA-like sequences."""
    named = {boxes['box_d']: 'D', **{p: "D'" for p in boxes['d_primes']}}
    starts = set(named) | {i for i in range(12, len(sno) - 3) if box_mismatches(sno[i:i + 4]) <= 1}
    best, s0 = None, pos - 1
    for box in starts:
        for i in range(max(0, box - MAX_DISTANCE), box):
            if (sno[i], rr[s0]) not in PAIRS:
                continue
            paired, spare = 1, 1
            for step, limit in ((1, box - 1 - i), (-1, i)):         # towards the box, then away from it
                k = 1
                while k <= limit and 0 <= s0 - step * k < len(rr):
                    if (sno[i + step * k], rr[s0 - step * k]) in PAIRS:
                        paired += 1
                    elif spare and k < limit and 0 <= s0 - step * (k + 1) < len(rr) and \
                            (sno[i + step * (k + 1)], rr[s0 - step * (k + 1)]) in PAIRS:
                        spare = 0
                    else:
                        break
                    k += 1
            if paired < MIN_WEAK:
                continue
            label = named.get(box)
            fits = 0 if label is None else 4 if label == prefer else 2 if prefer == 'NA' else 0
            key = (paired + 1.5 * spare + fits,
                   -abs(box - i - 5))
            if best is None or key > best[0]:
                best = key, box - i, f'{label or "unannotated " + sno[box:box + 4]} ({box + 1})'
    return best[1:] if best else ('NA', 'NA')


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

    # snoRNA table: the first row of each ID is used
    snornas, boxes, all_snornas = {}, {}, []
    for r in read_table(a.snornas, SNORNA_COLUMNS, SNORNA_REQUIRED):
        all_snornas.append(r)
        flag = lambda check, detail: r['problems'].append((check, detail))     # noqa: B023, E731
        blocked = 'NA' in (r['snorna_id'], r['sequence'])
        if r['species'] not in (a.species, 'NA'):
            flag('wrong_species', f'species is {r["species"]}, expected {a.species}')
            blocked = True
        if r['snorna_id'] in snornas:
            flag('duplicate_id', 'this ID is already used by an earlier row, which is the one used')
            blocked = True
        for col in ('guide_d_prime', 'guide_d'):
            r[col] = 'NA' if r[col] == 'NA' else rna(r[col]).replace(' ', '')
        if r['sequence'] != 'NA':
            r['sequence'] = rna(r['sequence'])
            bad = set(r['sequence']) - set('ACGU')
            if bad or len(r['sequence']) < MIN_LENGTH:
                flag('bad_sequence', f'contains {"".join(sorted(bad))}' if bad else f'shorter than {MIN_LENGTH} nt')
                blocked = True
        if 'NA' not in (r['start'], r['end'], r['strand']):
            if not (r['start'].isdigit() and r['end'].isdigit() and r['strand'] in ('+', '-')):
                flag('bad_coordinates', 'start and end must be numbers and strand + or -')
            elif r['sequence'] != 'NA' and int(r['end']) - int(r['start']) + 1 != len(r['sequence']):
                flag('length_mismatch', f'start and end span {int(r["end"]) - int(r["start"]) + 1} nt, '
                                        f'but the sequence has {len(r["sequence"])}')
        if r['name'] == 'NA':
            r['name'] = r['snorna_id']
        r['usable'] = 'no' if blocked else 'yes'
        if blocked:
            r['box_check'] = r['box_note'] = 'NA'
            continue
        for guide, _ in column_guides(r, missing=True):
            flag('guide_not_in_sequence', f'guide {guide} is not in the sequence')
        r['given_boxes'] = {c: r[c] for c in BOXES}
        boxes[r['snorna_id']] = check_boxes(r)
        snornas[r['snorna_id']] = r

    # site table
    kept, sites, seen, other = [], [], set(), 0
    for r in read_table(a.sites, SITE_COLUMNS, SITE_REQUIRED):
        if r['modification'] != 'NA' and r['modification'].lower() != 'nm':
            other += 1
            continue
        sites.append(r)
        flag = lambda check, detail: r['problems'].append((check, detail))     # noqa: B023, E731
        blocked = bool(r['problems'])
        if r['species'] not in (a.species, 'NA'):
            flag('wrong_species', f'species is {r["species"]}, expected {a.species}')
            blocked = True
        r['nucleotide'] = rna(r['nucleotide']) if r['nucleotide'] != 'NA' else 'NA'
        r['rrna_name'] = r['rrna']                 # in the output, rrna is SSU, LSU or 5.8S
        r['rrna_record'] = 'NA' if r['rrna'] == 'NA' else record_name(a.species, r['rrna_name'])
        if r['rrna'] != 'NA' and r['rrna_record'] not in rrnas:
            die(f'{a.sites}: {r["snorna_id"]} has a site on {r["rrna_name"]}, but there is no rRNA sequence '
                f'named {r["rrna_record"]}')
        r['rrna'], seq = rrnas.get(r['rrna_record'], ('NA', ''))
        if r['snorna_id'] != 'NA' and r['snorna_id'] not in snornas:
            listed = any(s['snorna_id'] == r['snorna_id'] for s in all_snornas)
            flag('unknown_snorna', 'its row in the snoRNA table cannot be used' if listed else
                 'not in the snoRNA table')
            blocked = True
        if seq and r['position'] != 'NA':
            if not r['position'].isdigit() or not 1 <= int(r['position']) <= len(seq):
                flag('bad_position', f'position is not within the rRNA (1-{len(seq)})')
                blocked = True
            elif r['nucleotide'] not in ('NA', seq[int(r['position']) - 1]):
                flag('nucleotide_mismatch', f'the rRNA has {seq[int(r["position"]) - 1]} at this position, '
                                            f'not {r["nucleotide"]}')
                blocked = True
        key = (r['snorna_id'], r['rrna_name'], r['position'])
        if 'NA' not in key:
            if key in seen:
                flag('duplicate_row', 'this snoRNA and site are already listed in an earlier row')
                blocked = True
            seen.add(key)
        if r['guide_box'] not in ('D', "D'", 'NA'):
            flag('bad_guide_box', f"guide_box must be D, D' or empty, not {r['guide_box']}")
        r['given_guide'], r['given_box'] = r['guide'], r['guide_box']
        if r['guide'] != 'NA':
            r['guide'] = r['given_guide'] = rna(r['guide'])
            if not blocked and r['guide'] not in snornas[r['snorna_id']]['sequence']:
                flag('guide_not_in_sequence', f'guide {r["guide"]} is not in the snoRNA sequence')
                r['guide'] = 'NA'                  # searched for instead; the given value is still reported
        if r['guide_box'] not in ('D', "D'"):
            r['guide_box'] = 'NA'
        if blocked:
            r['guide_check'], r['usable'] = 'not_checked', 'no'
        else:
            kept.append(r)

    # notes on the snoRNA table that need both tables or all sequences
    with_site, same = {r['snorna_id'] for r in sites}, {}
    for r in snornas.values():
        same.setdefault(r['sequence'], []).append(r['snorna_id'])
    for r in all_snornas:
        r['notes'] = []
        if r['snorna_id'] not in with_site:
            r['notes'].append(('no_site', 'no row in the site table'))
        twins = [i for i in same.get(r['sequence'], []) if i != r['snorna_id']]
        if twins and r['usable'] == 'yes':
            r['notes'].append(('same_sequence', f'same sequence as {", ".join(twins)}'))
        size = len(r['sequence'])
        if r['usable'] == 'yes' and not USUAL_LENGTH[0] <= size <= USUAL_LENGTH[1]:
            r['notes'].append(('unusual_length', f'{size} nt: ' + ('short, may be cut off' if size < USUAL_LENGTH[0]
                                                                   else 'long, may include extra sequence')))

    # +5 rule
    found, ok_of, by_guide, duplex = {}, {}, {}, {}            # by_guide: is the site paired at +5 of its given guide?
    for r in kept:
        sno, seq, pos = snornas[r['snorna_id']]['sequence'], rrnas[r['rrna_record']][1], int(r['position'])
        ok, spans = allowed(r, snornas[r['snorna_id']], boxes[r['snorna_id']])
        ok_of[id(r)] = ok
        given = r['guide'] != 'NA' or r['guide_box'] != 'NA' or column_guides(snornas[r['snorna_id']])
        box_starts = boxes[r['snorna_id']]['given']
        g = given_guide(sno, seq, pos, spans, box_starts) if r['guide'] != 'NA' else None
        if g and not g['given_box']:               # no given box after the guide: its end is less certain
            searched = find_guide(sno, seq, pos, ok, box_starts)
            if verdict(searched) in CLEAR:
                g = None
        by_guide[id(r)] = g is not None
        if g:
            r['guide_check'] = 'weak' if verdict(g) == 'no_guide' else verdict(g)
        else:
            g = find_guide(sno, seq, pos, ok if given else None, box_starts)
            r['guide_check'] = verdict(g)
        if r['guide_check'] != 'pass' and not (r['guide_check'] == 'degenerate_box' and g['given_box']):
            six = plus_six(sno, seq, pos, ok if given else None, box_starts)
            if six:
                g, r['guide_check'] = six, 'plus_6'
        if g and not g['given_box'] and r['guide_check'] not in ('pass', 'degenerate_box'):
            end_at_box(g, sno, box_starts)
        found[(r['snorna_id'], r['rrna_record'], pos)] = r['guide_check']
        duplex[id(r)] = g
        r['nearby_position'] = r['other_guide'] = r['other_guide_check'] = 'NA'
        if not given:
            r['guide_agrees'] = 'NA'
        elif r['guide_check'] == 'no_guide':
            r['guide_agrees'] = 'no'
        else:
            r['guide_agrees'] = 'yes' if any(overlaps(g, s) for s in spans) else 'other_box'
        if r['guide_agrees'] == 'no':
            alt = find_guide(sno, seq, pos, given=box_starts)
            if verdict(alt) != 'no_guide':
                r['other_guide'] = f"{sno[alt['start']:alt['end'] + 1]} ({alt['start'] + 1}-{alt['end'] + 1})"
                r['other_guide_check'] = WORDS[verdict(alt)]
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
        if r['guide_check'] in ('pass', 'degenerate_box', 'plus_6'):
            continue
        sno, (_, seq), pos = snornas[r['snorna_id']]['sequence'], rrnas[r['rrna_record']], int(r['position'])
        if any(found.get((r['snorna_id'], r['rrna_record'], pos + d)) in ('pass', 'degenerate_box')
               for d in (-2, -1, 1, 2)):
            r['guide_check'] = 'adjacent_site'
            continue
        if by_guide[id(r)]:                        # the site fits its given guide: weak, not shifted
            continue
        options = []
        for d in range(-SHIFT_RANGE, SHIFT_RANGE + 1):
            if d and 1 <= pos + d <= len(seq):
                g = find_guide(sno, seq, pos + d, ok_of[id(r)], boxes[r['snorna_id']]['given'])
                if verdict(g) == 'pass':
                    options.append((g['score'], -abs(d), pos + d))
        if options:
            r['guide_check'] = 'shifted'
            r['nearby_position'] = max(options)[2]
    guided = {}                                    # snoRNA -> starts of the boxes with a guide in front of them
    for r in kept:
        r['usable'] = 'yes'
        sno, bx, g = snornas[r['snorna_id']]['sequence'], boxes[r['snorna_id']], duplex[id(r)]
        at_box = r['guide_check'] in ('pass', 'degenerate_box', 'plus_6') or \
            r['guide_check'] == 'weak' and (g['given_box'] or by_guide[id(r)] or g['box_mm'] <= 2)
        if at_box:
            r['box_distance'] = 6 if r['guide_check'] == 'plus_6' else 5
            start = g['i'] + r['box_distance']
            guided.setdefault(r['snorna_id'], set()).add(start)
            label = "D'" if start in bx['d_primes'] else 'D' if start == bx['box_d'] else f'unannotated {sno[start:start + 4]}'
            r['distance_box'] = f'{label} ({start + 1})'
        else:
            r['box_distance'], r['distance_box'] = box_distance(
                sno, rrnas[r['rrna_record']][1], int(r['position']), bx, r['guide_box'])
        if r['guide_check'] in ('no_guide', 'shifted'):
            r['guide_check'] = {'NA': 'not_found', 5: 'other_box'}.get(r['box_distance'], 'other_distance')
        else:
            r['guide_check'] = WORDS.get(r['guide_check'], r['guide_check'])

    # box C was searched for before the guides were placed: search again if it is in or after a guide
    for i, starts in guided.items():
        r = snornas[i]
        if 'c_found' in r['box_note'] and boxes[i]['box_c'] + 7 > min(starts) - MIN_GUIDE:
            problems = list(r['problems'])
            r.update(r['given_boxes'])
            boxes[i] = check_boxes(r, starts)
            r['problems'] = problems               # the first check has already listed them

    # flags, in words
    flags = []
    for table, rows in (('snoRNA', all_snornas), ('site', sites)):
        for r in rows:
            r['data_check'] = ','.join(dict.fromkeys(c for c, _ in r['problems'])) or 'ok'
            lines = list(r['problems'])
            if table == 'snoRNA':
                r['data_note'] = ','.join(c for c, _ in r['notes']) or 'NA'
                lines += r['notes'] + [(c, BOX_WORDS[c]) for c in (r['box_check'] + ',' + r['box_note']).split(',')
                                       if c in BOX_WORDS]
            else:
                r['guide'], r['guide_box'] = r['given_guide'], r['given_box']
                for c in SITE_OUT:
                    r.setdefault(c, 'NA')
                if r['guide_check'] not in ('plus_5', 'not_checked'):
                    away = 'no pairing found near a box' if r['box_distance'] == 'NA' else \
                        f'paired {r["box_distance"]} nt from box {r["distance_box"]}'
                    lines.append((r['guide_check'], away))
            site = 'NA' if table == 'snoRNA' else f'{r["rrna_name"]}:{r["nucleotide"]}{r["position"]}'
            flags += [dict(species=a.species, table=table, snorna_id=r['snorna_id'], site=site, check=c, detail=d)
                      for c, d in lines]

    def write(path, columns, rows):
        with open(path, 'w', newline='') as fh:
            w = csv.DictWriter(fh, columns, delimiter='\t', extrasaction='ignore', lineterminator='\n')
            w.writeheader()
            w.writerows(rows)

    p = a.out_prefix
    write(f'{p}_modifications.validated.tsv', SITE_OUT, sites)
    write(f'{p}_snoRNA.validated.tsv', SNORNA_OUT, all_snornas)
    write(f'{p}_flags.tsv', FLAGS_OUT, flags)
    checks = ['plus_5', 'plus_5_unusual_box', 'plus_6', 'adjacent_site', 'short_pairing', 'other_distance', 'other_box',
              'not_found', 'not_checked']
    count = {c: sum(r['guide_check'] == c for r in sites) for c in checks}
    box_ok = sum(r['box_check'] == 'ok' for r in all_snornas)
    write(f'{p}_summary.tsv', ['species', 'snornas', 'snorna_data_problems', 'boxes_ok', 'box_problems', 'sites',
                               'site_data_problems', 'other_modifications', 'usable', 'at_plus_5'] + checks,
          [dict(species=a.species, snornas=len(all_snornas), boxes_ok=box_ok, box_problems=len(all_snornas) - box_ok,
                snorna_data_problems=sum(r['data_check'] != 'ok' for r in all_snornas), sites=len(sites),
                site_data_problems=sum(r['data_check'] != 'ok' for r in sites), other_modifications=other,
                usable=sum(r['usable'] == 'yes' for r in sites),
                at_plus_5=sum(r['box_distance'] == 5 for r in sites), **count)])


if __name__ == '__main__':
    main()
