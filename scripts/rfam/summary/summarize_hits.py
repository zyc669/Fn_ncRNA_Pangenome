#!/usr/bin/env python3
"""Summarize cmscan fmt 2 hits and decode the fields after trunc."""
import csv, gzip, sys
from collections import Counter, defaultdict
from pathlib import Path

root = Path(__file__).resolve().parents[3]
hits_path = Path(sys.argv[1]) if len(sys.argv) > 1 else root / 'results/rfam/cmscan/hits.tsv'
out_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else hits_path.parent
family_db = Path('/beegfs/xuhuan/database/rfam/Rfam-15.1.family.txt.gz')
meta = {}
with gzip.open(family_db, 'rt', encoding='latin-1') as fh:
    for line in fh:
        v = line.rstrip('\n').split('\t')
        if len(v) >= 20:
            meta[v[0]] = {'description': v[3], 'types': v[18]}

counts = Counter()
clans = Counter()
fields = {k: Counter() for k in ('trunc', 'inc', 'olp', 'strand')}
types = Counter()
rows = 0
with hits_path.open(newline='') as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        rows += 1
        counts[(r['accession'], r['family'])] += 1
        clans[r['clan']] += 1
        for k, c in fields.items(): c[r[k]] += 1
        raw = meta.get(r['accession'], {}).get('types', '')
        for t in (x.strip() for x in raw.split(';')):
            if t: types[t] += 1

out_dir.mkdir(parents=True, exist_ok=True)
with (out_dir / 'family_counts.tsv').open('w', newline='') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n')
    w.writerow(['accession', 'family', 'hits', 'rfam_types', 'description'])
    for (acc, fam), n in sorted(counts.items(), key=lambda x: (-x[1], x[0][1])):
        w.writerow([acc, fam, n, meta.get(acc, {}).get('types', ''), meta.get(acc, {}).get('description', '')])
with (out_dir / 'type_counts.tsv').open('w', newline='') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n')
    w.writerow(['rfam_type', 'hits'])
    w.writerows(sorted(types.items(), key=lambda x: (-x[1], x[0])))
with (out_dir / 'clan_counts.tsv').open('w', newline='') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n')
    w.writerow(['clan', 'hits'])
    w.writerows(sorted(clans.items(), key=lambda x: (-x[1], x[0])))
with (out_dir / 'hit_field_counts.tsv').open('w', newline='') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n')
    w.writerow(['field', 'value', 'hits'])
    for k, c in fields.items():
        w.writerows((k, v, n) for v, n in c.most_common())
print(f'{rows} hits, {len(counts)} families, {len(clans)} clans')
