#!/usr/bin/env python3
"""Create per-assembly Rfam family and hit summaries from cmscan hits.tsv."""
import csv, sys
from collections import Counter, defaultdict
from pathlib import Path
root = Path(__file__).resolve().parents[3]
hits_path = Path(sys.argv[1]) if len(sys.argv) > 1 else root / 'results/rfam/cmscan/hits.tsv'
out_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else hits_path.parent
species = {}
manifest = root / 'metadata/genome/rfam_inputs.tsv'
with manifest.open(newline='') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        species[r['refseq_accession']] = r['species_ncbi']
by_family = defaultdict(Counter)
by_assembly = defaultdict(Counter)
meta = {}
with hits_path.open(newline='') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        a, fam = r['assembly'], r['family']
        by_family[(a, r['accession'], fam, r['clan'])]['hits'] += 1
        by_family[(a, r['accession'], fam, r['clan'])]['trunc_no' if r['trunc']=='no' else 'trunc_yes'] += 1
        by_assembly[a]['hits'] += 1
        by_assembly[a][f'family:{fam}'] += 1
        by_assembly[a][f'clan:{r["clan"]}'] += 1
        by_assembly[a][f'trunc:{r["trunc"]}'] += 1
        meta[(r['accession'], fam, r['clan'])] = r['description']
out_dir.mkdir(parents=True, exist_ok=True)
with (out_dir / 'assembly_family_counts.tsv').open('w', newline='') as f:
    w = csv.writer(f, delimiter='\t', lineterminator='\n')
    w.writerow(['assembly','species_ncbi','accession','family','clan','hits','description'])
    for (a, acc, fam, clan), c in sorted(by_family.items()):
        w.writerow([a, species.get(a,''), acc, fam, clan, c['hits'], meta[(acc,fam,clan)]])
with (out_dir / 'assembly_summary.tsv').open('w', newline='') as f:
    w = csv.writer(f, delimiter='\t', lineterminator='\n')
    w.writerow(['assembly','species_ncbi','total_hits','unique_families','unique_clans','trunc_no','trunc_5prime','trunc_3prime','trunc_both'])
    for a in sorted(by_assembly):
        c=by_assembly[a]
        w.writerow([a, species.get(a,''), c['hits'], sum(k.startswith('family:') for k in c), sum(k.startswith('clan:') and k != 'clan:-' for k in c), c['trunc:no'], c["trunc:5'"], c["trunc:3'"], c["trunc:5'&3'"]])
print(f'{len(by_assembly)} assemblies, {len(by_family)} assembly-family rows')
