"""Write progress and the final report atomically, using only published result directories."""
import os, csv, sys, datetime, collections, tempfile, subprocess
from pathlib import Path
root = Path(__file__).resolve().parents[3]
inputs = root / 'metadata/genome/rfam_inputs.tsv'
work = root / 'results/rfam'
(work / 'qc').mkdir(parents=True, exist_ok=True)
os.chdir(work)
final = '--final' in sys.argv
pilot = Path('qc/rfam_pilot.id').read_text().strip()
batch = Path('qc/rfam_batch.id').read_text().strip()
jobs = {l.split()[0]:i for i,l in enumerate(Path('qc/rfam_jobs.tsv').read_text().splitlines(),1)}
rows = list(csv.DictReader(open(inputs),delimiter='\t'))
groups = collections.defaultdict(collections.Counter)
def temp(folder):
    return tempfile.NamedTemporaryFile('w',dir=folder,delete=False,encoding='utf-8',newline='')
status=temp('qc')
tab=csv.writer(status,delimiter='\t',lineterminator='\n')
tab.writerow(['refseq_accession','species_ncbi','assembly_status','input_status','rfam_status','hits','log','reason'])
if final:
    hits=temp('cmscan')
    ht=csv.writer(hits,delimiter='\t',lineterminator='\n')
    ht.writerow('assembly contig idx family accession clan seq_from seq_to strand start end score E-value trunc inc olp anyidx afrct1 afrct2 winidx wfrct1 wfrct2 mdl_len seq_len description'.split())
missing=[]
failed=[]
for r in rows:
    a=r['refseq_accession']
    g=groups[r['species_ncbi']]
    g['total']+=1
    folder=Path('cmscan',a)
    count=log=reason=''
    if a not in jobs:
        state='missing_input'
        reason='No genomic FASTA in NCBI package'
        missing.append(a)
    else:
        i=jobs[a]
        log=f'logs/rfam_{pilot if i<=2 else batch}_{i}'
        if (folder/'checked.sha256').exists():
            state='complete'
            count=int((folder/'count').read_text())
            if final:
                check=subprocess.run(['sha256sum','--quiet','-c','checked.sha256'],cwd=folder)
                if check.returncode or (folder/'input.sha256').read_text().strip()!=r['sha256']:
                    state='failed'
                    reason='Output or input checksum mismatch'
                    failed.append(a)
                    count=''
                else:
                    n=0
                    for line in open(folder/(a+'.tblout')):
                        if line.startswith('#') or not line.strip(): continue
                        # Infernal cmscan --fmt 2, 28 fixed fields and free-text description
                        v = line.rstrip().split(maxsplit=28)
                        if len(v) < 29 or v[11] not in ('+', '-'):
                            raise ValueError(f"Invalid cmscan row for {a}: {line}")
                        x, y = map(int, v[9:11])
                        ht.writerow([a, v[3], v[0], v[1], v[2], v[5], x, y, v[11],
                                     min(x,y), max(x,y), v[16], v[17], v[12],
                                     *v[18:26], v[26], v[27], v[28]])
                        n+=1
                    if n!=count: raise ValueError(a)
        elif final or (Path(log+'.out').exists() and 'exit=' in Path(log+'.out').read_text()):
            state='failed'
            failed.append(a)
            reason='No accepted result. See '+log+'.err'
        else:
            state='running' if Path(log+'.out').exists() else 'pending'
    tab.writerow([a,r['species_ncbi'],r['assembly_status'],r['status'],state,count,log,reason])
    g[state]+=1
status.close()
os.replace(status.name,'qc/rfam_status.tsv')
if final:
    hits.close()
    os.replace(hits.name,'cmscan/hits.tsv')
total=sum(groups.values(),collections.Counter())
title='运行进度'
if final: title='可用输入全部通过验收' if total['complete']==len(jobs) else '批次结束，仍有未通过的任务'
report=temp('.')
print('# Rfam 15.1 · '+title+'\n',file=report)
print(datetime.datetime.now().astimezone().isoformat(timespec='seconds'),f' · 试跑 {pilot} · 批量 {batch}\n',file=report)
print('|分组|清单|通过|运行中|待运行|失败|缺输入|\n|---|---:|---:|---:|---:|---:|---:|',file=report)
for name,c in [*groups.items(),('合计',total)]:
    print('|'+name+'|'+'|'.join(str(c[k]) for k in 'total complete running pending failed missing_input'.split())+'|',file=report)
print('\n[逐样本状态](qc/rfam_status.tsv) · [任务清单](qc/rfam_jobs.tsv)\n',file=report)
if final: print('[原始命中表](cmscan/hits.tsv) 保留重叠命中，坐标从 1 开始且包含两端。命中数不能直接解释为独立 RNA 数。\n',file=report)
if missing: print('NCBI 数据包未包含基因组 FASTA 的编号为 '+', '.join(missing)+'。\n',file=report)
if failed: print('未通过验收的编号为 '+', '.join(failed),file=report)
report.close()
os.replace(report.name,'RFAM_SUMMARY.md')
print(title,dict(total))
if final and failed: sys.exit(1)
