#!/usr/bin/env python3
"""Step 6. Compare each family with current Rfam and write candidate SEED alignments.

Rfam was not used to build the families. It is used here only to describe what would change:
  new         no member matches an Rfam family
  expand      one Rfam family matches some members; the others would be added
  covered     one Rfam family already matches every member
  merge       members match two or more Rfam families
  split       the Rfam family also matches another family of ours, and step 4 has more evidence
              against joining the two (different boxes, or unrelated between close species) than for it
  unresolved  as split, but without such evidence. This is the smaller part: most of the snoRNAs that
              match the Rfam family are in another family of ours, and we cannot say if they belong together
Rfam matches are read from the rfam_id column that step 2b adds to the snoRNA tables (NA = no match).

A family gets an alignment if it has at least 2 species and --min-seqs different sequences (counting the
Rfam SEED, if given). The others are listed in needs_homologs.tsv. Alignments are anchored on the boxes: box C, D' and D, and the guides
next to D' and D, are kept in fixed columns without gaps, and MAFFT L-INS-i aligns what lies between.
A missing D' box is placed from the most similar member that has one.

With --rfam-seed (Rfam.seed or Rfam.seed.gz), the sequences of the current SEEDs are added. Their boxes
are found by aligning our members to that SEED with Infernal. If an Rfam family is divided over several
of ours, its SEED goes to the part with most members; for a split, each sequence goes to the part with the
most similar member.

Each sequence has one row. Identical ones are named on the DE line of that row and in sequences.tsv,
which also gives where the D' box came from and boxes C or D with over 2 mismatches (unusual_box), e.g. in
truncated SEED sequences.

Alignments have no secondary structure: SS_cons is empty and must be added before they are used in Rfam.

Output: <outdir>/<family_id>.sto, or <family_id>.review.sto with a WARNING line for families to review;
        decisions.tsv (every family), needs_homologs.tsv, sequences.tsv (every sequence in an alignment)
"""
import argparse
import csv
import gzip
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict
from multiprocessing import Pool

BOX_C, BOX_D = ('AG', 'U', 'G', 'A', 'U', 'G', 'A'), ('C', 'U', 'G', 'A')
DECISIONS = ['family_id', 'label', 'review', 'warnings', 'n_species', 'n_snornas', 'ancestor', 'rfam_families',
             'members_without_rfam', 'same_rfam_family_in', 'alignment', 'n_sequences', 'n_from_rfam_seed', 'sites',
             'evidence', 'members']
NEEDS = ['family_id', 'label', 'n_species', 'different_sequences', 'reason', 'members']
SEQUENCES = ['family_id', 'name', 'source', 'species', 'accession', 'same_sequence_as', 'd_prime', 'unusual_box',
             'length']


def die(msg):
    sys.exit(f'ERROR: {msg}')


def read_tsv(path):
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def write_tsv(path, header, rows):
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, header, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def run(*cmd):
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode:
        die(f'{" ".join(cmd)}\n{p.stderr.strip() or p.stdout.strip()}')
    return p.stdout


def rfam_id(record):
    return record.get('rfam_id') or 'NA'


# ------------------------------------------------------------------ boxes
def mismatches(s, motif):
    s = s[:len(motif)]
    return sum(c not in m for c, m in zip(s, motif)) + len(motif) - len(s)


def best_box(seq, motif, around, reach, first=0, last=None):
    """Start of the best copy of a box within `reach` nt of a position; the nearest one wins a tie."""
    last = len(seq) if last is None else last
    starts = [i for i in range(max(first, around - reach), around + reach + 1) if i + len(motif) <= last]
    return min(starts, key=lambda i: (mismatches(seq[i:], motif), abs(i - around)), default=None)


def find_boxes(r, sites):
    """Box C (7 nt), D' and D (4 nt) of one of our snoRNAs, and the length of the guide next to D' and D."""
    seq, guides, dp_guides = r['sequence'], {}, {}
    for s in sites:
        if s['guide_start'] in ('', 'NA') or \
                s['guide_check'] in ('other_distance', 'other_box', 'not_found'):      # guide not placed
            continue
        end = int(s['guide_end'])
        box = end + next((k for k in range(5) if seq[end + k:end + k + 4] == s['box_seq']), 0)
        length = box - int(s['guide_start']) + 1
        if s['found_box'] == "D'":
            dp_guides[box] = max(length, dp_guides.get(box, 0))
        elif length > guides.get(s['found_box'], (0, 0))[1]:
            guides[s['found_box']] = (box, length)
    # several annotated D' boxes (D' guides ending at different boxes): the first listed is aligned on
    annotated = [int(v) - 1 for v in r['box_d_prime'].split(',')] if r['box_d_prime'] not in ('', 'NA') else []
    if len(annotated) > 1:
        if annotated[0] in dp_guides:
            guides["D'"] = (annotated[0], dp_guides[annotated[0]])
    elif dp_guides:
        box = max(dp_guides, key=dp_guides.get)                 # longest; first site on a tie, as before
        guides["D'"] = (box, dp_guides[box])
    out = {'guide': {}}
    d = int(r['box_d']) - 1                                    # box positions were set in step 1
    if 'D' in guides:
        d = guides['D'][0]
        out['guide']['D'] = guides['D'][1]
    c = int(r['box_c']) - 1
    dp, how = None, 'none'
    if "D'" in guides:
        dp, how = guides["D'"][0], 'guide'
        out['guide']["D'"] = guides["D'"][1]
    elif annotated:
        dp, how = annotated[0], 'annotated'
    if dp is not None and not c + 7 <= dp <= d - 4:
        dp = None
    out.update(C=c, Dp=dp, D=d, how=how if dp is not None else 'none')
    return out


# ------------------------------------------------------------------ alignment
def mafft(seqs, folder):
    """Align {name: sequence}. Empty sequences become gap rows."""
    full = {k: s for k, s in seqs.items() if s}
    if len(full) < 2 or len(set(full.values())) == 1:
        rows = full
    else:
        path = os.path.join(folder, 'segment.fa')
        names = list(full)
        with open(path, 'w') as fh:
            fh.writelines(f'>{i}\n{full[k]}\n' for i, k in enumerate(names))
        out, n = {}, None
        for line in run('mafft', '--quiet', '--nuc', '--localpair', '--maxiterate', '1000', path).splitlines():
            if line.startswith('>'):
                n = names[int(line[1:])]
                out[n] = ''
            else:
                out[n] += line.strip().upper().replace('T', 'U')
        rows = out
    width = max(map(len, rows.values()), default=0)
    return {k: rows.get(k, '-' * width) for k in seqs}


def place_missing(seqs, boxes, folder):
    """Give every sequence a D' box: that of the most similar member that has one."""
    have = [k for k in seqs if boxes[k]['Dp'] is not None]
    lack = [k for k in seqs if boxes[k]['Dp'] is None]
    if not have or not lack:
        return bool(have)
    inner = {k: seqs[k][boxes[k]['C'] + 7:boxes[k]['D']] for k in seqs}
    aln = mafft(inner, folder)
    for k in lack:
        def identity(o):
            return sum(x == y != '-' for x, y in zip(aln[k], aln[o]))
        near = max(have, key=lambda o: (identity(o), o))
        offset, column = boxes[near]['Dp'] - boxes[near]['C'] - 7, -1
        for column, ch in enumerate(aln[near]):
            offset -= ch != '-'
            if offset < 0:
                break
        guess = boxes[k]['C'] + 7 + sum(ch != '-' for ch in aln[k][:column])
        boxes[k]['Dp'] = best_box(seqs[k], BOX_D, guess, 4, first=boxes[k]['C'] + 7, last=boxes[k]['D'])
        boxes[k]['how'] = 'inferred' if boxes[k]['Dp'] is not None else 'none'
    return all(boxes[k]['Dp'] is not None for k in seqs)


def anchored(seqs, boxes, folder):
    """Align sequences on their boxes. Returns the rows, a line marking the boxes, one marking the guides."""
    with_dp = place_missing(seqs, boxes, folder)
    rows, box_line, guide_line = {k: '' for k in seqs}, '', ''

    def add(part, box='.', guide='.'):
        nonlocal box_line, guide_line
        width = len(next(iter(part.values())))
        for k in seqs:
            rows[k] += part[k]
        box_line += box * width
        guide_line += guide * width

    flank = max(boxes[k]['C'] for k in seqs)
    add({k: seqs[k][:boxes[k]['C']].rjust(flank, '-') for k in seqs})
    add({k: seqs[k][boxes[k]['C']:boxes[k]['C'] + 7] for k in seqs}, 'C')
    at = {k: boxes[k]['C'] + 7 for k in seqs}
    for key, label, mark in (('Dp', "D'", 'd'), ('D', 'D', 'D')):
        if key == 'Dp' and not with_dp:
            continue
        lengths = [boxes[k]['guide'][label] for k in seqs if label in boxes[k]['guide']]
        room = min(boxes[k][key] - at[k] for k in seqs)
        core = max(0, min(min(lengths), room)) if lengths else 0       # gap-free stretch next to the box
        add(mafft({k: seqs[k][at[k]:boxes[k][key] - core] for k in seqs}, folder))
        if core:
            add({k: seqs[k][boxes[k][key] - core:boxes[k][key]] for k in seqs}, guide='g')
        add({k: seqs[k][boxes[k][key]:boxes[k][key] + 4] for k in seqs}, mark)
        at = {k: boxes[k][key] + 4 for k in seqs}
    tail = max(len(seqs[k]) - at[k] for k in seqs)
    add({k: seqs[k][at[k]:].ljust(tail, '-') for k in seqs})
    for k in seqs:
        if rows[k].replace('-', '') != seqs[k]:
            die(f'{k}: the alignment changed the sequence')
    return rows, box_line, guide_line


# ------------------------------------------------------------------ Rfam SEEDs
def read_seeds(path, wanted):
    """{accession: Stockholm text} of the wanted families."""
    out, block, acc = {}, [], None
    with (gzip.open if path.endswith('.gz') else open)(path, 'rt', encoding='latin-1') as fh:
        for line in fh:
            block.append(line)
            if line.startswith('#=GF AC'):
                acc = line.split()[2]
            elif line.startswith('//'):
                if acc in wanted:
                    out[acc] = ''.join(block)
                block, acc = [], None
    return out


def stockholm_rows(text):
    rows = defaultdict(str)
    for line in text.splitlines():
        if line and not line.startswith(('#', '//')):
            name, part = line.split()
            rows[name] += part
    return dict(rows)


def clean(row):
    return re.sub(r'[^A-Z]', '', row.upper()).replace('T', 'U')


def seed_boxes(text, members, seqs, boxes, folder):
    """Align our members to a SEED with Infernal and copy their boxes to the SEED sequences.

    Returns {SEED name: (sequence, boxes, name of the most similar member)}."""
    path = lambda name: os.path.join(folder, name)               # noqa: E731
    with open(path('seed.sto'), 'w', encoding='utf-8') as fh:
        fh.write(text)
    with open(path('members.fa'), 'w') as fh:
        fh.writelines(f'>member_{i}\n{seqs[m]}\n' for i, m in enumerate(members))
    run('cmbuild', '-F', path('seed.cm'), path('seed.sto'))
    rows = stockholm_rows(run('cmalign', '--cpu', '0', '--mapali', path('seed.sto'), path('seed.cm'), path('members.fa')))
    ours = {m: rows.pop(f'member_{i}') for i, m in enumerate(members)}

    def column(row, position):                                   # column of a 0-based sequence position
        for c, ch in enumerate(row):
            position -= ch.isalpha()
            if position < 0:
                return c

    out = {}
    for name, row in rows.items():
        seq = clean(row)
        # copy from the most similar member; ties go to the first one
        near = max(members, key=lambda m: sum(x.upper() == y.upper() and x.isalpha() for x, y in zip(row, ours[m])))
        b = {'guide': {}, 'how': 'none', 'Dp': None}
        guess = {k: sum(ch.isalpha() for ch in row[:column(ours[near], boxes[near][k])])
                 for k in ('C', 'Dp', 'D') if boxes[near][k] is not None}
        b['D'] = best_box(seq, BOX_D, guess['D'], 3)
        b['C'] = best_box(seq, BOX_C, guess['C'], 3, last=b['D'])
        if None in (b['C'], b['D']):
            out[name] = (seq, None, near)                        # box C or D is missing from the SEED sequence
            continue
        if 'Dp' in guess:
            b['Dp'] = best_box(seq, BOX_D, guess['Dp'], 3, first=b['C'] + 7, last=b['D'])
            b['how'] = 'rfam_seed' if b['Dp'] is not None else 'none'
        out[name] = (seq, b, near)
    return out


# ------------------------------------------------------------------ one family
def one_family(job):
    """Align one family. Returns its Stockholm text and the rows of sequences.tsv."""
    fid, title, warnings, members, records, seeds = job
    with tempfile.TemporaryDirectory() as folder:
        seqs = {m: records[m]['sequence'] for m in members}
        boxes = {m: records[m]['boxes'] for m in members}
        info, dropped, own = {}, [], {}
        for m in members:
            r = records[m]
            # coordinates that step 1 flagged are not used as a name
            full = not re.search('missing_(accession|start|end|strand)|bad_coordinates|length_mismatch', r['data_check'])
            if full:                # Rfam style: a minus-strand sequence is named end-start (larger first)
                a, b = r['start'], r['end']
                if r.get('strand') in ('+', '-'):
                    a, b = sorted((a, b), key=int, reverse=r['strand'] == '-')
                name = f'{r["accession"]}/{a}-{b}'
            else:
                name = f'{r["species"]}|{r["snorna_id"]}'
            own[m] = re.sub(r'\s+', '_', name)
            info[own[m]] = {'family_id': fid, 'name': own[m], 'source': 'input', 'species': r['species'],
                            'accession': r['accession'], 'same_sequence_as': 'NA', 'length': len(r['sequence']),
                            'about': f'{r["name"]} ({r["snorna_id"]}) {r["species"].replace("_", " ")}'}
        if len(own) != len(set(own.values())):
            die(f'{fid}: two snoRNAs have the same accession and coordinates')
        seqs = {own[m]: s for m, s in seqs.items()}
        boxes = {own[m]: dict(b) for m, b in boxes.items()}
        for acc, (text, hits, keep) in seeds.items():
            for name, (seq, b, _) in seed_boxes(text, [own[m] for m in hits], seqs, boxes, folder).items():
                if keep is not None and name not in keep:
                    continue
                if b is None:
                    dropped.append(f'{name} ({acc})')
                elif name not in seqs:
                    seqs[name], boxes[name] = seq, b
                    info[name] = {'family_id': fid, 'name': name, 'source': acc, 'species': 'NA',
                                  'accession': name.split('/')[0], 'same_sequence_as': 'NA', 'length': len(seq),
                                  'about': f'from the SEED of {acc}'}
        # One row per sequence, preferably the one from a SEED, because it has an accession. Our snoRNAs
        # that differ from a SEED sequence only in length are the same sequence too
        kept = []
        for k in sorted(seqs, key=lambda k: (info[k]['source'] == 'input', k)):
            s, ours = seqs[k], info[k]['source'] == 'input'
            twin = next((o for o in kept if seqs[o] == s or ours and info[o]['source'] != 'input'
                         and (s in seqs[o] or seqs[o] in s)), None)
            if twin:
                info[k]['same_sequence_as'] = twin
                info[twin]['about'] += f'; same sequence as {k if not ours else info[k]["about"]}'
            else:
                kept.append(k)
        used = {k: seqs[k] for k in sorted(kept, key=lambda k: (info[k]['source'] != 'input', k))}
        rows, box_line, guide_line = anchored(used, boxes, folder)
    for k, i in info.items():
        i['d_prime'] = boxes[k]['how']
        odd = [b for b, motif in (('C', BOX_C), ('D', BOX_D)) if mismatches(seqs[k][boxes[k][b]:], motif) > 2]
        i['unusual_box'] = ','.join(odd) or 'NA'

    if dropped:
        warnings = warnings + [f'left out, box C or D missing: {", ".join(dropped)}']
    pad = max(map(len, rows)) + 2
    pad = max(pad, len('#=GC SS_cons') + 2)
    text = ['# STOCKHOLM 1.0', '', f'#=GF ID   {fid}', f'#=GF DE   {title}']
    text += [f'#=GF CC   WARNING: {w}' for w in warnings]
    text += ['#=GF CC   Candidate made by site2seed-cdsno. No secondary structure was predicted.',
             "#=GF CC   boxes: C = box C, d = box D', D = box D. guides: g = guide next to its box.", '']
    text += [f'#=GS {k.ljust(pad)}DE {info[k]["about"]}' for k in rows] + ['']
    text += [k.ljust(pad) + row.replace('-', '.') for k, row in rows.items()]
    text += ['#=GC SS_cons'.ljust(pad) + '.' * len(box_line), '#=GC boxes'.ljust(pad) + box_line,
             '#=GC guides'.ljust(pad) + guide_line, '//', '']
    from_seed = sum(info[k]['source'] != 'input' for k in rows)
    return fid, '\n'.join(text), [info[k] for k in sorted(info)], len(rows), from_seed, dropped


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--families', required=True)
    ap.add_argument('--pairs', required=True)
    ap.add_argument('--site-columns', required=True)
    ap.add_argument('--snornas', required=True, nargs='+')
    ap.add_argument('--min-seqs', type=int, default=2)
    ap.add_argument('--rfam-seed')
    ap.add_argument('--cpus', type=int, default=1)
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--decisions', default='decisions.tsv')
    ap.add_argument('--needs-homologs', default='needs_homologs.tsv')
    ap.add_argument('--sequences', default='sequences.tsv')
    a = ap.parse_args()

    records = {f'{r["species"]}:{r["snorna_id"]}': r for path in a.snornas for r in read_tsv(path)
               if r['usable'] == 'yes'}
    sites = defaultdict(list)
    for s in read_tsv(a.site_columns):
        sites[f'{s["species"]}:{s["snorna_id"]}'].append(s)
    families = {f['family_id']: f for f in read_tsv(a.families)}
    if not families:
        die(f'{a.families} has no families')
    for f in families.values():
        f['list'] = f['members'].split(',')
        for m in f['list']:
            if m not in records:
                die(f'{m} is in {a.families} but not in the snoRNA tables')
            records[m]['boxes'] = find_boxes(records[m], sites[m])
    verdict = {}
    for p in read_tsv(a.pairs):
        v = p['verdict']
        if v == 'box_switch' and 'NA' not in (p['z'], p['cutoff']) and float(p['z']) >= float(p['cutoff']):
            v = 'similar_but_box_switch'                         # contradictory, often a wrong box annotation
        verdict[frozenset((f'{p["species_a"]}:{p["snorna_a"]}', f'{p["species_b"]}:{p["snorna_b"]}'))] = v

    # Which of our families does each Rfam family match?
    hits = defaultdict(lambda: defaultdict(list))
    for fid, f in families.items():
        for m in f['list']:
            if rfam_id(records[m]) != 'NA':
                hits[records[m]['rfam_id']][fid].append(m)
    main_part, relation = {}, defaultdict(dict)
    for acc, parts in hits.items():
        main_part[acc] = max(parts, key=lambda n: (len(parts[n]), int(families[n]['n_species']), n))
        for x in parts:
            for y in parts:
                if x < y:
                    found = [verdict.get(frozenset((m, o))) for m in parts[x] for o in parts[y]]
                    against = [v for v in found if v in ('box_switch', 'unrelated')]
                    linked = [v for v in found if v in ('two_sites', 'similarity')]
                    relation[acc][x, y] = ('/'.join(sorted(set(against))) if len(against) > len(linked)
                                           else 'undecided')

    def related(acc, x, y):
        return relation[acc][min(x, y), max(x, y)]

    labels = {}
    for fid, f in families.items():
        accs = sorted((acc for acc in hits if fid in hits[acc]), key=lambda acc: (-len(hits[acc][fid]), acc))
        f['accs'] = accs
        f['shared'] = [(acc, o, related(acc, fid, o)) for acc in accs for o in sorted(hits[acc]) if o != fid]
        if not accs:
            labels[fid] = 'new'
        elif len(accs) > 1:
            labels[fid] = 'merge'
        elif any(r != 'undecided' for _, o, r in f['shared'] if main_part[accs[0]] in (fid, o)):
            labels[fid] = 'split'
        elif main_part[accs[0]] != fid:
            labels[fid] = 'unresolved'
        elif len(hits[accs[0]][fid]) < len(f['list']):
            labels[fid] = 'expand'
        else:
            labels[fid] = 'covered'

    texts = {}
    if a.rfam_seed:
        texts = read_seeds(a.rfam_seed, set(hits))
        missing = sorted(set(hits) - set(texts))
        if missing:
            print(f'WARNING: not in {a.rfam_seed}: {", ".join(missing)}', file=sys.stderr)

    # For a confirmed split, share the SEED out over the parts by similarity
    portion = {}
    for acc, parts in hits.items():
        top = main_part[acc]
        split = [top] + [n for n in parts if n != top and related(acc, top, n) != 'undecided']
        if acc not in texts:
            continue
        portion[acc, top] = None                                 # None = the whole SEED
        if len(split) > 1:
            owner = {m: n for n in split for m in parts[n]}
            with tempfile.TemporaryDirectory() as folder:
                placed = seed_boxes(texts[acc], sorted(owner), {m: records[m]['sequence'] for m in owner},
                                    {m: records[m]['boxes'] for m in owner}, folder)
            for n in split:
                portion[acc, n] = {name for name, (_, _, near) in placed.items() if owner[near] == n}

    jobs, needs, rows = [], [], {}
    for fid, f in families.items():
        warnings = []
        if f['patchy_sites'] != 'NA':
            warnings.append(f'patchy species distribution at {f["patchy_sites"]}, separate origins are possible')
        if int(f['conflicts']):
            warnings.append(f'{f["conflicts"]} snoRNA(s) also fitted another family, see conflicts.tsv')
        seeds = {acc: (texts[acc], hits[acc][fid], portion[acc, fid]) for acc in f['accs'] if (acc, fid) in portion}
        different = {records[m]['sequence'] for m in f['list']}
        for text, _, keep in seeds.values():
            different |= {clean(row) for name, row in stockholm_rows(text).items() if keep is None or name in keep}
        different = len(different)
        rows[fid] = {
            'family_id': fid, 'label': labels[fid], 'review': f['review'],
            'warnings': '; '.join(warnings) or 'NA', 'n_species': f['n_species'], 'n_snornas': f['n_snornas'],
            'ancestor': f['ancestor'],
            'rfam_families': ','.join(f'{acc}:{len(hits[acc][fid])}' for acc in f['accs']) or 'NA',
            'members_without_rfam': sum(rfam_id(records[m]) == 'NA' for m in f['list']),
            'same_rfam_family_in': ','.join(f'{o}({acc},{r})' for acc, o, r in f['shared']) or 'NA',
            'alignment': 'NA', 'n_sequences': 'NA', 'n_from_rfam_seed': 'NA',
            'sites': f['sites'], 'evidence': f['evidence'], 'members': f['members']}
        reason = ('only one species' if int(f['n_species']) < 2 else
                  f'fewer than {a.min_seqs} different sequences' if different < a.min_seqs else None)
        if reason:
            needs.append({'family_id': fid, 'label': labels[fid], 'n_species': f['n_species'],
                          'different_sequences': different, 'reason': reason, 'members': f['members']})
            continue
        what = {'new': 'New family', 'expand': 'Expansion of', 'covered': 'Same snoRNAs as', 'merge': 'Merge of',
                'split': 'Part of', 'unresolved': 'Possibly part of'}[labels[fid]]
        title = f'{what} {"+".join(f["accs"])}'.strip() + f'; box C/D snoRNA guiding {f["sites"]}'
        jobs.append((fid, title, warnings, f['list'], {m: records[m] for m in f['list']}, seeds))

    os.makedirs(a.outdir, exist_ok=True)
    sequence_rows = []
    with Pool(a.cpus) as pool:
        for fid, text, info, n, from_seed, dropped in pool.imap(one_family, jobs):
            review = rows[fid]['review'] == 'yes'
            name = f'{fid}.review.sto' if review else f'{fid}.sto'
            with open(os.path.join(a.outdir, name), 'w') as fh:
                fh.write(text)
            rows[fid].update(alignment=name, n_sequences=n, n_from_rfam_seed=from_seed)
            sequence_rows += [{k: i[k] for k in SEQUENCES} for i in info]
    write_tsv(a.decisions, DECISIONS, rows.values())
    write_tsv(a.needs_homologs, NEEDS, needs)
    write_tsv(a.sequences, SEQUENCES, sequence_rows)


if __name__ == '__main__':
    main()
