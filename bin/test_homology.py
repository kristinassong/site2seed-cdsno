#!/usr/bin/env python3
"""Step 4. Decide which snoRNAs guiding the same conserved site are related, using the species tree.

Guides of one site look alike because they pair with the same rRNA, so that likeness is not evidence
of relatedness. Two snoRNAs are linked only by evidence from outside the shared guide:

  two_sites    both also guide a second site (within --site-shift columns), from the same box and with
               a separate guide. Two matching guides are unlikely to evolve twice
  similarity   the sequences are similar with all known guides hidden. z compares the pair with
               snoRNAs of the same two species that guide other sites

How similar is similar enough depends on how closely related the species are. Pairs are sorted by the
last common group of their two species (level), and each level gets its own z cutoff: the lowest one,
from --z-min up, at which at most --max-false of the linked pairs are expected by chance. The share of
unrelated pairs is estimated for each level from the scores; it is small between close species and large
between distant ones, which therefore need more similarity. A level with fewer than --min-pairs same-site
pairs uses the next wider one; --z-default is used if none has enough.

Step 3 also gives groups of snoRNAs from two neighbouring columns with the same nucleotide
(<rrna>_<column>-<column>), and of sites with several snoRNAs in one species only. Both are tested like a
site, but do not count for the cutoffs. Sites in rRNA inserts are used for two_sites only if they are in a
group, because the alignment says little there.

Sites whose guide and box step 1 could not place (guide_check other_distance, other_box or not_found) take
part too, but say nothing about boxes: they give no two_sites and no box_switch.

Pairs that are not linked:
  box_switch   the site is guided from box D in one and D' in the other. Never joined. The same goes for
               neighbouring sites, unless the two also share a site
  unrelated    as dissimilar as unrelated snoRNAs, between species so close that at least --min-detect
               of the same-site pairs are recognisably similar. Points to separate origins
  undecided    everything else. Between distant species even true relatives lose their similarity, so
               a low z is not evidence of convergent evolution

Clusters are built along the species tree, from close to distant species. Two clusters are joined if
at least --min-link of their cross pairs are linked; every species pair has the same weight. They are
never joined if their most closely related species show them to be unrelated.

Output (<out-prefix>...):
  pairs.tsv          every pair of candidates at every site, with the evidence
  clusters.tsv       one row per cluster, with its spread over the species tree (pattern):
                       single_species, continuous (no gaps),
                       gaps    one origin plus losses is the simplest explanation
                       patchy  separate origins would be simpler: review, could be convergence
                     Only species with another usable guide at the site count as a loss. Species
                     without one are listed as unknown, because their data may be incomplete
  cluster_pairs.tsv  why clusters at the same site were kept apart (from their closest species)
  calibration.tsv    z cutoff of every level and the numbers behind it
"""
import argparse
import csv
import itertools
import os
import sys
from collections import defaultdict
from multiprocessing import Pool

os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np                                                          # noqa: E402

from species_tree import parse_newick, tips                                 # noqa: E402

MATCH, MISMATCH, GAP = 2, -1, -2               # a hidden base (N) scores 0 against anything
MIN_CONTROLS = 10                              # fewer control snoRNAs give no z
SAME = 'same_species'
UNPLACED = {'other_distance', 'other_box', 'not_found'}   # step 1 guide_check: which guide and box is not clear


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


# ------------------------------------------------------------------ similarity with the guides hidden
def hide_guides(seq, rows):
    """Replace every guide found by step 1, up to its box, by N."""
    out = list(seq)
    for r in rows:
        if r['guide_start'] in ('', 'NA'):
            continue
        end = int(r['guide_end'])
        to_box = next((k for k in range(5) if seq[end + k:end + k + 4] == r['box_seq']), 0)
        for i in range(int(r['guide_start']) - 1, end + to_box):
            out[i] = 'N'
    return ''.join(out)


def start_worker(seqs):
    global CODES, PADDED, LENGTHS, SCORES
    code = {c: i for i, c in enumerate('ACGUN')}
    CODES = [np.array([code.get(c, 4) for c in s]) for s in seqs]
    LENGTHS = np.array([len(c) for c in CODES])
    PADDED = np.full((len(seqs), LENGTHS.max()), 5)
    for i, c in enumerate(CODES):
        PADDED[i, :len(c)] = c
    SCORES = np.full((5, 6), MISMATCH, np.float32)
    np.fill_diagonal(SCORES, MATCH)
    SCORES[4, :] = SCORES[:, 4] = 0
    SCORES[:, 5] = -99                         # padding


def align_row(i):
    """Overlap alignment scores (free end gaps) of sequence i against sequences i, i+1, ..."""
    others, lengths = PADDED[i:], LENGTHS[i:]
    n, width = others.shape
    gaps = GAP * np.arange(width + 1, dtype=np.float32)
    prev, best = np.zeros((n, width + 1), np.float32), np.full(n, -np.inf, np.float32)
    for base in CODES[i]:
        cur = np.zeros_like(prev)
        cur[:, 1:] = np.maximum(prev[:, :-1] + SCORES[base][others], prev[:, 1:] + GAP)
        prev = np.maximum.accumulate(cur - gaps, axis=1) + gaps
        best = np.maximum(best, prev[np.arange(n), lengths])
    inside = np.arange(width + 1) <= lengths[:, None]
    return np.maximum(best, np.where(inside, prev, -np.inf).max(axis=1))


def all_scores(seqs, cpus):
    with Pool(cpus, start_worker, (seqs,)) as pool:
        rows = pool.map(align_row, range(len(seqs)), chunksize=8)
    d = np.zeros((len(seqs), len(seqs)), np.float32)
    for i, row in enumerate(rows):
        d[i, i:] = d[i:, i] = row
    return d


def z_scores(d, sp, shares_site):
    """z of every pair against control snoRNAs that share no site. Both directions, keeping the lower.

    Median and MAD are used, so a few relatives among the controls matter little."""
    z = np.full(d.shape, np.nan)
    for s in np.unique(sp):
        own = np.flatnonzero(sp == s)
        for i in range(len(d)):
            controls = d[i, own[~shares_site[i, own]]]
            if len(controls) < MIN_CONTROLS:
                continue
            mid = np.median(controls)
            spread = max(1.4826 * np.median(abs(controls - mid)), 0.5 * controls.std(), 1e-6)
            z[i, own] = (d[i, own] - mid) / spread
    return np.minimum(z, z.T)                  # nan if either direction has too few controls


# ------------------------------------------------------------------ species tree
class Tree:
    def __init__(self, path):
        with open(path) as fh:
            self.root = parse_newick(fh.read())
        self.level, self.parent, self.nodes = {}, {}, []       # nodes: children before parents
        self._walk(self.root)

    def _walk(self, n):
        for k in n['kids']:
            self._walk(k)
            self.parent[id(k)] = n
        n['tips'] = frozenset(t['name'] for t in tips(n))
        n['name'] = n['name'] or 'ancestor_of_' + '+'.join(sorted(n['tips']))
        self.nodes.append(n)
        for x, y in itertools.combinations(n['kids'], 2):
            for a in x['tips']:
                for b in y['tips']:
                    self.level[a, b] = self.level[b, a] = n['name']

    def between(self, a, b):
        return SAME if a == b else self.level[a, b]

    def spread(self, members, known):
        """(ancestor, losses if there was one origin, number of separate origins without losses)."""
        top = next(n for n in self.nodes if members <= n['tips'])

        def count(n):
            have = n['tips'] & known
            if not have:
                return 0, 0
            if not have & members:
                return 1, 0
            if have <= members:
                return 0, 1
            parts = [count(k) for k in n['kids']]
            return sum(p[0] for p in parts), sum(p[1] for p in parts)

        return (top['name'], *count(top))


# ------------------------------------------------------------------ pairs
def two_sites(guides_a, guides_b, shift):
    """Do both have matching guides at two sites, each with its own stretch of the snoRNA?"""
    match = [(x, y) for x in guides_a for y in guides_b
             if x['rrna'] == y['rrna'] and x['box'] == y['box'] and abs(x['column'] - y['column']) <= shift]
    apart = lambda g, h: g['end'] < h['start'] or h['end'] < g['start']     # noqa: E731
    for (x1, y1), (x2, y2) in itertools.combinations(match, 2):
        if apart(x1, x2) and apart(y1, y2):
            return True
    return False


def calibrate(level_rows, null, tree, a):
    """One z cutoff per level. level_rows: level -> z of same-site pairs; null: level -> z of others."""
    order = [SAME] + [n['name'] for n in reversed(tree.nodes) if n['kids']]
    parent = {n['name']: tree.parent[id(n)]['name'] for n in tree.nodes if n['kids'] and id(n) in tree.parent}
    cal = {}
    for lv in order:
        same, other = np.array(level_rows.get(lv, [])), np.array(null.get(lv, []))
        row = {'level': lv, 'same_site_pairs': len(same), 'control_pairs': len(other), 'based_on': lv,
               'unrelated_share': None, 'cutoff': None, 'linkable': 0.0, 'unrelated_below': None}
        if len(same) >= a.min_pairs and len(other) >= a.min_pairs:
            # unrelated pairs fall evenly around the control median; related ones lie above it
            share = min(1.0, 2 * float((same <= np.median(other)).mean()))
            row['unrelated_share'] = share
            for t in np.arange(a.z_min, same.max() + 0.1, 0.1):
                if share * (other >= t).mean() * len(same) <= a.max_false * (same >= t).sum():
                    row.update(cutoff=round(float(t), 1), linkable=float((same >= t).mean()))
                    break
            row['unrelated_below'] = float(np.percentile(other, 95))
        elif lv in parent and cal[parent[lv]]['based_on'] != '--z-default':
            up = cal[parent[lv]]
            row.update({k: up[k] for k in ('based_on', 'unrelated_share', 'cutoff', 'linkable', 'unrelated_below')})
        else:
            row.update(based_on='--z-default', cutoff=a.z_default)
        cal[lv] = row
    return cal


# ------------------------------------------------------------------ clusters
def link_share(x, y, pairs, sp):
    """Share of linked cross pairs (every species pair weighs the same) and mean z; None if a box differs."""
    by_species, zs = defaultdict(list), []
    for i in x:
        for j in y:
            p = pairs[min(i, j), max(i, j)]
            if p['verdict'] == 'box_switch':
                return None
            by_species[sp[i], sp[j]].append(p['linked'])
            zs.append(0 if np.isnan(p['z']) else p['z'])
    return np.mean([np.mean(v) for v in by_species.values()]), np.mean(zs)


def cluster(members, pairs, sp, tree, min_link):
    """Average-link clustering, done at each node of the tree before moving to a more distant one."""
    clusters = [[i] for i in members]
    for node in tree.nodes:
        while True:
            inside = [c for c in clusters if all(sp[i] in node['tips'] for i in c)]
            best = None
            for x, y in itertools.combinations(inside, 2):
                s = link_share(x, y, pairs, sp)
                if (s and s[0] >= min_link and (best is None or s > best[0])
                        and closest_verdict(x, y, pairs, sp, tree)[0] != 'unrelated'):
                    best = (s, x, y)
            if not best:
                break
            _, x, y = best
            clusters = [c for c in clusters if c is not x and c is not y] + [sorted(x + y)]
    return sorted(clusters, key=lambda c: (-len({sp[i] for i in c}), -len(c), c))


def closest_verdict(x, y, pairs, sp, tree):
    """Verdict between two clusters, from the pairs of their most closely related species."""
    found = [(min(i, j), max(i, j)) for i in x for j in y]
    rank = {n['name']: len(n['tips']) for n in tree.nodes if n['kids']}
    rank[SAME] = 1
    nearest = min(rank[pairs[p]['level']] for p in found)
    near = [pairs[p] for p in found if rank[pairs[p]['level']] == nearest]
    verdicts = [p['verdict'] for p in near]
    if any(pairs[p]['verdict'] == 'box_switch' for p in found):
        verdict = 'box_switch'
    elif verdicts.count('unrelated') > len(verdicts) / 2:
        verdict = 'unrelated'
    else:
        verdict = 'undecided'
    zs = [p['z'] for p in near if not np.isnan(p['z'])]
    return verdict, near[0]['level'], max(zs) if zs else float('nan')


# ------------------------------------------------------------------ main
def num(x, digits=2):
    return 'NA' if x is None or np.isnan(x) else f'{x:.{digits}f}'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--groups', required=True, nargs='+', help='group files of step 3')
    ap.add_argument('--site-columns', required=True)
    ap.add_argument('--snornas', required=True, nargs='+')
    ap.add_argument('--tree', required=True)
    ap.add_argument('--z-min', type=float, default=2.0)
    ap.add_argument('--z-default', type=float, default=3.0)
    ap.add_argument('--max-false', type=float, default=0.05)
    ap.add_argument('--min-pairs', type=int, default=30)
    ap.add_argument('--min-detect', type=float, default=0.8)
    ap.add_argument('--site-shift', type=int, default=3)
    ap.add_argument('--min-link', type=float, default=0.5)
    ap.add_argument('--cpus', type=int, default=1)
    ap.add_argument('--out-prefix', default='')
    a = ap.parse_args()

    tree = Tree(a.tree)
    seq = {(r['species'], r['snorna_id']): r['sequence'] for path in a.snornas for r in read_tsv(path)
           if r['usable'] == 'yes'}
    keys = sorted(seq)
    index = {k: i for i, k in enumerate(keys)}
    sp = np.array([k[0] for k in keys])
    if set(sp) - tree.root['tips']:
        die(f'not in the species tree: {", ".join(sorted(set(sp) - tree.root["tips"]))}')

    rows_of, at_site = defaultdict(list), defaultdict(set)
    for r in read_tsv(a.site_columns):
        i = index[r['species'], r['snorna_id']]
        rows_of[i].append(r)
        at_site[r['site_id']].add(i)
    shares_site = np.eye(len(keys), dtype=bool)
    for members in at_site.values():
        shares_site[np.ix_(sorted(members), sorted(members))] = True

    sites, neighbours, confirmed = {}, set(), set()            # sites: site -> {snoRNA: boxes used there}
    placed = defaultdict(lambda: defaultdict(set))             # the same for neighbours, without unclear boxes
    for path in a.groups:
        for r in read_tsv(path):
            i = index[r['species'], r['snorna_id']]
            boxes = sites.setdefault(r['group_id'], {}).setdefault(i, set())
            boxes.add(r['guide_box'] if r['guide_check'] in UNPLACED else r['found_box'])
            if r['group_id'] != r['site_id']:
                neighbours.add(r['group_id'])
                if r['guide_check'] not in UNPLACED:
                    placed[r['group_id']][i].add(r['found_box'])
            confirmed.add((i, r['rrna'], r['alignment_column']))
    if not sites:
        die('no candidates in the group files')
    for site in neighbours:                                    # possible relatives, so no controls for z
        shares_site[np.ix_(sorted(sites[site]), sorted(sites[site]))] = True

    guides = {i: [dict(site=r['site_id'], rrna=r['rrna'], column=int(r['alignment_column']), box=r['found_box'],
                       start=int(r['guide_start']), end=int(r['guide_end']))
                  for r in rows if r['guide_check'] not in UNPLACED
                  and (r['in_model'] == 'yes' or (i, r['rrna'], r['alignment_column']) in confirmed)]
              for i, rows in rows_of.items()}

    z = z_scores(all_scores([hide_guides(seq[k], rows_of[i]) for i, k in enumerate(keys)], a.cpus), sp, shares_site)

    # Neighbouring sites guided from different boxes
    other_box = {(i, j) for boxes in placed.values() for i, j in itertools.combinations(sorted(boxes), 2)
                 if not boxes[i] & boxes[j]}

    # Evidence for every same-site pair
    all_pairs, same_site, once = {}, defaultdict(list), set()
    for site, boxes in sorted(sites.items()):
        several = len({sp[i] for i in boxes}) > 1              # sites of one species do not count for the cutoffs
        for i, j in itertools.combinations(sorted(boxes), 2):
            def box_at(k):
                out = defaultdict(set)
                for g in guides[k]:
                    out[g['site']].add(g['box'])
                return out
            bi, bj = box_at(i), box_at(j)
            p = {'level': tree.between(sp[i], sp[j]), 'z': float(z[i, j]),
                 'two_sites': two_sites(guides[i], guides[j], a.site_shift),
                 'switch': any(not bi[s] & bj[s] for s in bi.keys() & bj.keys()) or
                           (i, j) in other_box and not {r['site_id'] for r in rows_of[i]} & {r['site_id'] for r in rows_of[j]}}
            all_pairs[site, i, j] = p
            if site not in neighbours and several and not p['switch'] and (i, j) not in once and not np.isnan(p['z']):
                once.add((i, j))                               # a pair sharing two sites counts once
                same_site[p['level']].append(p['z'])

    null = defaultdict(list)
    for s, t in itertools.combinations_with_replacement(sorted(set(sp)), 2):
        block = np.ix_(sp == s, sp == t)
        keep = ~shares_site[block] & ~np.isnan(z[block])
        null[tree.between(s, t)].extend(z[block][keep])
    cal = calibrate(same_site, null, tree, a)

    for p in all_pairs.values():
        c = cal[p['level']]
        similar = c['cutoff'] is not None and p['z'] >= c['cutoff']
        if p['switch']:
            p['verdict'] = 'box_switch'
        elif p['two_sites']:
            p['verdict'] = 'two_sites'
        elif similar:
            p['verdict'] = 'similarity'
        elif c['unrelated_below'] is not None and c['linkable'] >= a.min_detect and p['z'] < c['unrelated_below']:
            p['verdict'] = 'unrelated'
        else:
            p['verdict'] = 'undecided'
        p['linked'] = p['verdict'] in ('two_sites', 'similarity')

    # Clusters of every site
    name = lambda i: ':'.join(keys[i])                         # noqa: E731
    pair_rows, cluster_rows, between_rows = [], [], []
    for site, boxes in sorted(sites.items()):
        members = sorted(boxes)
        pairs = {(i, j): all_pairs[site, i, j] for i, j in itertools.combinations(members, 2)}
        clusters = cluster(members, pairs, sp, tree, a.min_link)
        number = {i: n for n, c in enumerate(clusters, 1) for i in c}
        known = {sp[i] for i in members}
        for (i, j), p in pairs.items():
            pair_rows.append({
                'site_id': site, 'species_a': sp[i], 'snorna_a': keys[i][1], 'species_b': sp[j],
                'snorna_b': keys[j][1], 'level': p['level'], 'box_a': '/'.join(sorted(boxes[i])),
                'box_b': '/'.join(sorted(boxes[j])), 'two_sites': 'yes' if p['two_sites'] else 'no',
                'z': num(p['z']), 'cutoff': num(cal[p['level']]['cutoff'], 1), 'verdict': p['verdict'],
                'same_cluster': 'yes' if number[i] == number[j] else 'no'})
        for n, c in enumerate(clusters, 1):
            have = {sp[i] for i in c}
            ancestor, losses, origins = tree.spread(have, known)
            below = next(x['tips'] for x in tree.nodes if have <= x['tips'])
            used = {pairs[p]['verdict'] for p in itertools.combinations(c, 2) if pairs[p]['linked']}
            pattern = ('single_species' if len(have) == 1 else 'continuous' if losses == 0
                       else 'gaps' if losses < origins else 'patchy')
            cluster_rows.append({
                'site_id': site, 'cluster': n, 'n_species': len(have), 'n_snornas': len(c),
                'ancestor': ancestor, 'evidence': ','.join(sorted(used)) or 'NA', 'pattern': pattern,
                'losses_if_one_origin': losses, 'origins_if_no_losses': origins,
                'species_with_other_guide': ','.join(sorted((below & known) - have)) or 'NA',
                'species_unknown': ','.join(sorted(below - known)) or 'NA',
                'members': ','.join(map(name, c))})
        for (n, x), (m, y) in itertools.combinations(enumerate(clusters, 1), 2):
            verdict, level, top = closest_verdict(x, y, pairs, sp, tree)
            between_rows.append({'site_id': site, 'cluster_a': n, 'cluster_b': m, 'closest_level': level,
                                 'best_z_at_level': num(top), 'verdict': verdict})

    write_tsv(a.out_prefix + 'pairs.tsv', list(pair_rows[0]), pair_rows)
    write_tsv(a.out_prefix + 'clusters.tsv', list(cluster_rows[0]), cluster_rows)
    write_tsv(a.out_prefix + 'cluster_pairs.tsv',
              ['site_id', 'cluster_a', 'cluster_b', 'closest_level', 'best_z_at_level', 'verdict'], between_rows)
    write_tsv(a.out_prefix + 'calibration.tsv', list(cal[SAME]), [
        {**c, 'unrelated_share': num(c['unrelated_share']), 'cutoff': num(c['cutoff'], 1), 'linkable': num(c['linkable']),
         'unrelated_below': num(c['unrelated_below'])} for c in cal.values()])


if __name__ == '__main__':
    main()
