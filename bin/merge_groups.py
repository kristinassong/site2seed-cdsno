#!/usr/bin/env python3
"""Step 5. Combine the clusters of all sites into families, so that every snoRNA is in one family.

A snoRNA that guides two conserved sites is in two clusters of step 4, one per site. Clusters that
share a snoRNA are joined into one family if
  - they share more than half of the smaller cluster, or the snoRNAs found in only one of them are
    linked to at least --min-link of the other, in both directions. Every species pair has the same weight
  - no pair between them guides a site from different boxes (box_switch)
  - their most closely related species do not show them to be unrelated
Pairs that share no site were never compared and do not count. Clusters sharing most are joined first.

If two clusters share a snoRNA but cannot be joined, the snoRNA goes to the family where it is linked to
the most other species, then to the one with the larger share of linked species. The choice is written to conflicts.tsv.

Existing Rfam families are not used: the aim is to revise them, so they cannot guide the result.

Output:
  families.tsv        one row per family. review = yes if a member cluster was patchy (see step 4;
                      patchy_sites) or if a snoRNA was disputed (conflicts)
  family_members.tsv  one row per snoRNA
  conflicts.tsv       snoRNAs that fitted more than one family

usage: merge_groups.py --clusters clusters.tsv --pairs pairs.tsv --tree species_tree.nwk --min-link 0.5
"""
import argparse
import itertools
from collections import defaultdict

from test_homology import SAME, Tree, die, read_tsv, write_tsv

LINKED = {'two_sites', 'similarity'}
FAMILY = ['family_id', 'n_species', 'n_snornas', 'ancestor', 'species', 'sites', 'evidence', 'review',
          'patchy_sites', 'conflicts', 'members']
MEMBER = ['family_id', 'species', 'snorna_id', 'family_sites', 'step4_clusters']
CONFLICT = ['snorna', 'kept_in', 'also_fitted', 'kept_sites', 'other_sites', 'reason', 'linked_species_kept',
            'linked_species_other']


def species(m):
    return m.split(':', 1)[0]


class Evidence:
    """What step 4 found for each pair. A pair has the same verdict at every site it shares."""

    def __init__(self, rows, tree):
        self.verdict, self.level = {}, {}
        for r in rows:
            k = frozenset((f'{r["species_a"]}:{r["snorna_a"]}', f'{r["species_b"]}:{r["snorna_b"]}'))
            if self.verdict.setdefault(k, r['verdict']) != r['verdict']:
                die(f'{" and ".join(k)} have different verdicts at different sites')
            self.level[k] = r['level']
        self.size = {n['name']: len(n['tips']) for n in tree.nodes if n['kids']}
        self.size[SAME] = 1

    def linked_share(self, new, group):
        """Share of linked pairs between new snoRNAs and a group; None if no pair was compared."""
        by_species = defaultdict(list)
        for a, b in itertools.product(new, group):
            v = self.verdict.get(frozenset((a, b)))
            if v is not None:
                by_species[tuple(sorted((species(a), species(b))))].append(v in LINKED)
        if not by_species:
            return None
        return sum(sum(v) / len(v) for v in by_species.values()) / len(by_species)

    def compare(self, x, y):
        """(share of linked pairs, reason they cannot be joined or None) for two sets of snoRNAs."""
        shares = [self.linked_share(x - y, y), self.linked_share(y - x, x)]
        share = min((s for s in shares if s is not None), default=1.0)      # one set holds the other
        pairs = [k for k in map(frozenset, itertools.product(x - y, y - x)) if k in self.verdict]
        if any(self.verdict[k] == 'box_switch' for k in pairs):
            return share, 'box_switch'
        nearest = min((self.size[self.level[k]] for k in pairs), default=None)
        close = [self.verdict[k] == 'unrelated' for k in pairs if self.size[self.level[k]] == nearest]
        return share, 'unrelated' if sum(close) > len(close) / 2 else None

    def support(self, m, others):
        """Other species in a family in which the snoRNA has a linked relative: (number, share)."""
        linked = {species(o) for o in others if self.verdict.get(frozenset((m, o))) in LINKED} - {species(m)}
        everyone = {species(o) for o in others} - {species(m)}
        return len(linked), len(linked) / len(everyone) if everyone else 0.0


def merge(families, evidence, min_link):
    """Join families sharing snoRNAs, best supported first, until none can be joined."""
    tested = {}
    while True:
        best = None
        for i, j in itertools.combinations(sorted(families), 2):
            x, y = families[i]['members'], families[j]['members']
            shared = len(x & y)
            if not shared:
                continue
            if (i, j) not in tested:
                tested[i, j] = evidence.compare(x, y)
            share, problem = tested[i, j]
            overlap = shared / min(len(x), len(y))
            if problem is None and (overlap > 0.5 or share >= min_link):
                score = (overlap, shared, share, -i, -j)
                if best is None or score > best[0]:
                    best = (score, i, j)
        if best is None:
            return tested
        _, i, j = best
        families[i]['members'] |= families[j]['members']
        families[i]['clusters'] += families[j]['clusters']
        del families[j]
        tested = {k: v for k, v in tested.items() if i not in k and j not in k}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--clusters', required=True)
    ap.add_argument('--pairs', required=True)
    ap.add_argument('--tree', required=True)
    ap.add_argument('--min-link', type=float, default=0.5)
    ap.add_argument('--out', default='families.tsv')
    ap.add_argument('--members', default='family_members.tsv')
    ap.add_argument('--conflicts', default='conflicts.tsv')
    a = ap.parse_args()

    tree = Tree(a.tree)
    evidence = Evidence(read_tsv(a.pairs), tree)
    clusters = read_tsv(a.clusters)
    if not clusters:
        die(f'{a.clusters} has no clusters')
    for c in clusters:
        c['members'] = set(c['members'].split(','))
    families = {n: {'members': set(c['members']), 'clusters': [c]} for n, c in enumerate(clusters)}
    tested = merge(families, evidence, a.min_link)

    # snoRNAs still in several families go to the one they fit best
    where = defaultdict(list)
    for n, f in families.items():
        for m in f['members']:
            where[m].append(n)
    full = {n: set(f['members']) for n, f in families.items()}
    disputes = []
    for m, ns in sorted(where.items()):
        if len(ns) == 1:
            continue
        fit = {n: evidence.support(m, full[n]) for n in ns}
        keep = max(ns, key=lambda n: (*fit[n], len(full[n]), -n))
        for n in ns:
            if n != keep:
                families[n]['members'].discard(m)
                reason = tested[min(n, keep), max(n, keep)][1] or 'too_few_links'
                disputes.append((m, keep, n, reason, fit[keep], fit[n]))

    ranked = sorted((n for n, f in families.items() if f['members']),
                    key=lambda n: (-len({species(m) for m in families[n]['members']}),
                                   -len(families[n]['members']), sorted(families[n]['members'])))
    name = {n: f'family_{i:04d}' for i, n in enumerate(ranked, 1)}
    sites = {n: sorted({c['site_id'] for c in f['clusters'] if c['members'] & f['members']})
             for n, f in families.items()}

    family_rows, member_rows = [], []
    for n in ranked:
        members = families[n]['members']
        have = {species(m) for m in members}
        patchy = sorted({c['site_id'] for c in families[n]['clusters']
                         if c['pattern'] == 'patchy' and c['members'] & members})
        used = {evidence.verdict.get(frozenset(p)) for p in itertools.combinations(members, 2)} & LINKED
        disputed = sum(n in (keep, other) for _, keep, other, *_ in disputes)
        family_rows.append({
            'family_id': name[n], 'n_species': len(have), 'n_snornas': len(members),
            'ancestor': next(x['name'] for x in tree.nodes if have <= x['tips']),
            'species': ','.join(sorted(have)), 'sites': ','.join(sites[n]),
            'evidence': ','.join(sorted(used)) or 'NA', 'review': 'yes' if patchy or disputed else 'no',
            'patchy_sites': ','.join(patchy) or 'NA', 'conflicts': disputed, 'members': ','.join(sorted(members))})
        for m in sorted(members):
            own = [c for c in families[n]['clusters'] if m in c['members']]
            member_rows.append({
                'family_id': name[n], 'species': species(m), 'snorna_id': m.split(':', 1)[1],
                'family_sites': ','.join(sorted({c['site_id'] for c in own})),
                'step4_clusters': ','.join(sorted(f'{c["site_id"]}/{c["cluster"]}' for c in own))})
    write_tsv(a.out, FAMILY, family_rows)
    write_tsv(a.members, MEMBER, member_rows)
    write_tsv(a.conflicts, CONFLICT, [
        {'snorna': m, 'kept_in': name[keep], 'also_fitted': name.get(other, 'no_members_left'),
         'kept_sites': ','.join(sites[keep]),
         'other_sites': ','.join(sorted({c['site_id'] for c in families[other]['clusters']})), 'reason': reason,
         'linked_species_kept': s1[0], 'linked_species_other': s2[0]}
        for m, keep, other, reason, s1, s2 in disputes])


if __name__ == '__main__':
    main()
