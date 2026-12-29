import csv, os, re
from pathlib import Path
root = Path(__file__).resolve().parents[3]
inputs = root / 'metadata/genome/rfam_inputs.tsv'
work = root / 'results/rfam'
(work / 'qc').mkdir(parents=True, exist_ok=True)
os.chdir(work)
def read(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))
rows = read(inputs)
jobs = {}
for r in rows:
    a = r['refseq_accession']
    if not re.fullmatch(r'GCF_[0-9]{9}\.[0-9]+', a) or a in jobs:
        raise ValueError(a)
    if r['status'] != 'verified' or not re.fullmatch('[0-9a-f]{64}', r['sha256']):
        raise ValueError(a)
    if not (root / 'rawdata/genome' / (a + '.fna')).is_file():
        raise FileNotFoundError(a)
    jobs[a] = a+'\t'+r['sha256']+'\n'
if len(jobs) != 653:
    raise ValueError('Expected 653 assemblies')
pilot = ['GCF_000007325.1','GCF_000262225.1']
content = ''.join(jobs.pop(a) for a in pilot) + ''.join(jobs.values())
p = Path('qc/rfam_jobs.tsv')
if p.exists():
    if p.read_text() != content:
        raise ValueError("Existing job list differs")
else:
    p.write_text(content)
