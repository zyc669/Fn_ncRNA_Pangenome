#!/usr/bin/env python3
"""Create a self-contained, filterable HTML preview of Rfam results."""
from __future__ import annotations
import csv, html, json, sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "results/rfam/processed"

def read_tsv(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def main():
    data = Path(sys.argv[1]) if len(sys.argv) > 1 else DATA
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else data / "rfam_preview.html"
    summary = {r["metric"]: int(r["value"]) for r in read_tsv(data / "rfam_nonredundant_summary.tsv")}
    assemblies = read_tsv(data / "rfam_assembly_summary.tsv")
    families = read_tsv(data / "rfam_family_summary.tsv")
    famasm = read_tsv(data / "rfam_family_assembly_long.tsv")
    loci = read_tsv(data / "rfam_hits_nonredundant.tsv")
    genomes = sorted(assemblies, key=lambda r: (r.get("species_ncbi", ""), r["assembly"]))
    gids = [r["assembly"] for r in genomes]
    gspecies = [r.get("species_ncbi", "") for r in genomes]
    families.sort(key=lambda r: (-int(r["assembly_count"]), r["accession"]))
    fids = [r["accession"] for r in families]
    states = {}
    for r in famasm:
        full, trunc = int(r["full_hit_count"]), int(r["truncated_hit_count"])
        states[r["assembly"] + "|" + r["accession"]] = 1 if full and not trunc else 2 if trunc and not full else 3
    species = sorted({r.get("species_ncbi", "") for r in assemblies})
    species_count = {s: sum(r.get("species_ncbi", "") == s for r in assemblies) for s in species}
    species_family = []
    for s in species:
        aset = {r["assembly"] for r in assemblies if r.get("species_ncbi", "") == s}
        for a in fids:
            vals = [states.get(g + "|" + a, 0) for g in aset]
            if any(vals):
                species_family.append({"species": s, "accession": a, "present": sum(v > 0 for v in vals), "n": len(vals)})
    payload = {"summary": summary, "assemblies": assemblies, "families": families, "famasm": famasm,
               "loci": loci, "gids": gids, "gspecies": gspecies, "fids": fids, "species": species,
               "speciesCount": species_count, "speciesFamily": species_family, "states": states}
    blob = json.dumps(payload, ensure_ascii=False, separators=(",", ":"))
    def assembly_svg(rows):
        W, H = 1040, 390
        left, top, pw, ph = 70, 42, 420, 260
        max_x = max(int(r["accepted_hit_count"]) for r in rows) or 1
        max_y = max(int(r["nonredundant_locus_count"]) for r in rows) or 1
        out = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="Assembly QC plots">', '<rect width="100%" height="100%" fill="white"/>']
        out += [f'<text x="{left+pw/2}" y="20" text-anchor="middle" font-size="15" font-weight="600">Accepted hits vs nonredundant loci</text>']
        out += [f'<line x1="{left}" y1="{top+ph}" x2="{left+pw}" y2="{top+ph}" stroke="#667085"/>', f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top+ph}" stroke="#667085"/>']
        out += [f'<text x="{left+pw/2}" y="{top+ph+38}" text-anchor="middle" font-size="12">Accepted hits</text>', f'<text x="18" y="{top+ph/2}" transform="rotate(-90 18 {top+ph/2})" text-anchor="middle" font-size="12">Nonredundant loci</text>']
        for i in range(5):
            x = left + pw*i/4; y = top + ph - ph*i/4
            out.append(f'<line x1="{x:.1f}" y1="{top+ph}" x2="{x:.1f}" y2="{top+ph+5}" stroke="#667085"/><text x="{x:.1f}" y="{top+ph+20}" text-anchor="middle" font-size="10">{int(max_x*i/4)}</text>')
            out.append(f'<line x1="{left-5}" y1="{y:.1f}" x2="{left}" y2="{y:.1f}" stroke="#667085"/><text x="{left-9}" y="{y+3:.1f}" text-anchor="end" font-size="10">{int(max_y*i/4)}</text>')
        for r in rows:
            x = left + pw*int(r["accepted_hit_count"])/max_x
            y = top + ph - ph*int(r["nonredundant_locus_count"])/max_y
            frac = int(r["truncated_hit_count"])/max(1, int(r["accepted_hit_count"]))
            color = "#d73027" if frac >= .10 else "#fdae61" if frac > 0 else "#2c7fb8"
            out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.5" fill="{color}" fill-opacity=".65"><title>{html.escape(r["assembly"])}&#10;Accepted hits: {r["accepted_hit_count"]}&#10;Loci: {r["nonredundant_locus_count"]}&#10;Truncated fraction: {100*frac:.1f}%</title></circle>')
        # Histogram of per-assembly truncation fractions.
        bx, by, bw, bh = 590, 42, 390, 260
        bins = [0]*10
        for r in rows:
            frac = int(r["truncated_hit_count"])/max(1, int(r["accepted_hit_count"]))
            bins[min(9, int(frac*10))] += 1
        ymax = max(bins) or 1
        out += [f'<text x="{bx+bw/2}" y="20" text-anchor="middle" font-size="15" font-weight="600">Assembly truncation fraction</text>', f'<line x1="{bx}" y1="{by+bh}" x2="{bx+bw}" y2="{by+bh}" stroke="#667085"/>', f'<line x1="{bx}" y1="{by}" x2="{bx}" y2="{by+bh}" stroke="#667085"/>']
        for i, n in enumerate(bins):
            x = bx + i*bw/10 + 2; h = bh*n/ymax
            out.append(f'<rect x="{x:.1f}" y="{by+bh-h:.1f}" width="{bw/10-4:.1f}" height="{h:.1f}" fill="#fdae61"><title>{i*10}–{(i+1)*10}%: {n} assemblies</title></rect>')
        out += [f'<text x="{bx+bw/2}" y="{by+bh+38}" text-anchor="middle" font-size="12">Truncated accepted hits (%)</text>', f'<text x="{bx-42}" y="{by+bh/2}" transform="rotate(-90 {bx-42} {by+bh/2})" text-anchor="middle" font-size="12">Assemblies</text>']
        out += ['<circle cx="600" cy="350" r="4" fill="#2c7fb8"/><text x="610" y="354" font-size="11">0% truncated</text><circle cx="700" cy="350" r="4" fill="#fdae61"/><text x="710" y="354" font-size="11">&gt;0% truncated</text><circle cx="820" cy="350" r="4" fill="#d73027"/><text x="830" y="354" font-size="11">≥10% truncated</text></svg>']
        return ''.join(out)

    def family_svg(rows, fam_rows):
        counts = defaultdict(Counter)
        for r in rows:
            full, trunc = int(r["full_hit_count"]), int(r["truncated_hit_count"])
            state = "full_only" if full and not trunc else "both" if full and trunc else "truncated_only"
            counts[r["accession"]][state] += 1
        W, row_h, top, left, bar_w = 1160, 18, 48, 205, 700
        H = top + row_h*len(fam_rows) + 45
        out = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="Family coverage plot">', '<rect width="100%" height="100%" fill="white"/>', f'<text x="{left+bar_w/2}" y="22" text-anchor="middle" font-size="15" font-weight="600">Family coverage across assemblies</text>']
        for i, r in enumerate(fam_rows):
            y = top + i*row_h
            out.append(f'<text x="{left-8}" y="{y+12}" text-anchor="end" font-size="10">{html.escape(r["accession"])} {html.escape(r["family"])[:28]}</text>')
            x = left
            for key, color, label in [("full_only", "#2c7fb8", "Full only"), ("both", "#7b3294", "Full + truncated"), ("truncated_only", "#fdae61", "Truncated only")]:
                n = counts[r["accession"]][key]
                w = bar_w*n/653
                if w > 0:
                    out.append(f'<rect x="{x:.1f}" y="{y+2}" width="{w:.1f}" height="13" fill="{color}"><title>{html.escape(r["accession"])} {label}: {n} assemblies</title></rect>')
                x += w
        axis_y = top + row_h*len(fam_rows) + 5
        out += [f'<line x1="{left}" y1="{axis_y}" x2="{left+bar_w}" y2="{axis_y}" stroke="#667085"/>']
        for i in range(4):
            x = left + bar_w*i/3
            out.append(f'<text x="{x:.1f}" y="{axis_y+18}" text-anchor="middle" font-size="10">{int(653*i/3)}</text>')
        out += ['<rect x="900" y="12" width="12" height="12" fill="#2c7fb8"/><text x="918" y="22" font-size="11">Full only</text><rect x="990" y="12" width="12" height="12" fill="#7b3294"/><text x="1008" y="22" font-size="11">Full + truncated</text><rect x="900" y="30" width="12" height="12" fill="#fdae61"/><text x="918" y="40" font-size="11">Truncated only</text></svg>']
        return ''.join(out)

    assembly_plot = assembly_svg(assemblies)
    family_plot = family_svg(famasm, families)
    page = r'''<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Rfam 15.1 result preview</title><style>
:root{--blue:#2c7fb8;--orange:#fdae61;--purple:#7b3294;--ink:#253447;--muted:#667085;--line:#d8dee8;--bg:#f5f7fb}*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);font:14px/1.45 system-ui,-apple-system,Segoe UI,sans-serif}main{max-width:1500px;margin:auto;padding:24px}h1{margin:0 0 4px}h2{margin:28px 0 10px;font-size:20px}.note,.small{color:var(--muted)}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:10px}.card,.panel{background:white;border:1px solid var(--line);border-radius:10px}.card{padding:14px}.card b{display:block;font-size:25px}.card span{color:var(--muted)}.panel{padding:16px;margin-top:14px;overflow:auto}.barrow{display:grid;grid-template-columns:150px 1fr 110px;align-items:center;gap:8px;margin:8px 0}.bar{height:18px;background:#edf1f6;border-radius:4px;overflow:hidden}.bar i{display:block;height:100%}.scroll{max-height:500px;overflow:auto;border:1px solid var(--line)}table{border-collapse:collapse;width:100%;background:white}th,td{padding:6px 8px;border-bottom:1px solid #edf0f4;text-align:left;white-space:nowrap}th{position:sticky;top:0;background:#f7f9fc}.sortable{cursor:pointer}.sortable:after{content:" ↕";color:#98a2b3;font-size:11px}.sortable.asc:after{content:" ↑";color:#253447}.sortable.desc:after{content:" ↓";color:#253447}.num{text-align:right;font-variant-numeric:tabular-nums}input,select{padding:7px 9px;border:1px solid #cdd5df;border-radius:6px;background:white}.controls{display:flex;gap:8px;flex-wrap:wrap;margin:8px 0}.heatwrap{display:grid;grid-template-columns:270px 1fr;border:1px solid var(--line);overflow:auto;max-height:650px}.heatlabels{padding-top:22px}.heatlabel{height:16px;line-height:16px;font-size:11px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;padding-right:4px}#heatcanvas{image-rendering:pixelated;cursor:crosshair}.legend{display:flex;gap:15px;flex-wrap:wrap;color:var(--muted);margin:8px 0}.legend i{display:inline-block;width:13px;height:13px;vertical-align:-2px;border:1px solid #ccd2da}#tip{position:fixed;display:none;pointer-events:none;background:#172536;color:white;padding:8px 10px;border-radius:6px;font-size:12px;z-index:5}
</style></head><body><main><h1>Rfam 15.1 result preview</h1><p class="note">All hits with <code>inc = !</code> are retained. Coordinate clustering is used only for independent-locus summaries. Current NCBI names are provisional grouping labels and can later be replaced with the Bakta and 2026 taxonomy metadata.</p>
<section class="panel"><h2 style="margin-top:0">Methods</h2><p>This preview is based on <code>results/rfam/cmscan/hits.tsv</code> from Rfam 15.1 <code>cmscan</code>. All records passing the Rfam inclusion threshold (<code>inc = !</code>) are retained, including truncated and overlapping hits. For coordinate summaries, records on the same assembly, contig and strand are clustered when their intervals overlap. All model accessions within a cluster are retained, and the highest-score record is used as the primary model. Family presence uses one record per assembly and Rfam accession. The family × genome state is coded as absent, complete, truncated only, or complete plus truncated. Current NCBI names are used only as provisional grouping labels. Assembly level is taken from the project genome metadata.</p></section><section class="cards" id="cards"></section><h2>1. Overall QC</h2><div class="panel"><h3>Assembly-level overview</h3>__ASSEMBLY_PLOT__</div><div class="panel"><div id="truncbars"></div><p class="small">Truncated hits remain in the discovery statistics.</p></div><div class="panel"><h3>Assembly-level QC</h3><div class="scroll"><table id="assemblyTable"><thead><tr><th>Assembly</th><th>Current NCBI label</th><th>Assembly level</th><th>Accepted hits</th><th>Nonredundant loci</th><th>Family count</th><th>Truncated hits</th><th>Overlap hits</th></tr></thead><tbody></tbody></table></div></div>
<h2>2. Family distribution</h2><div class="panel"><h3>Family coverage by assembly state</h3>__FAMILY_PLOT__</div><div class="panel"><div class="scroll"><table id="familyTable"><thead><tr><th>Accession</th><th>Family</th><th>Clan</th><th>Assembly coverage</th><th>Species coverage</th><th>Accepted hits</th><th>Loci</th><th>Full hits</th><th>Truncated hits</th></tr></thead><tbody></tbody></table></div></div><div class="panel"><h3>Family × provisional NCBI species</h3><div class="scroll"><table id="speciesTable"><thead></thead><tbody></tbody></table></div></div>
<h2>3. Locus drill-down</h2><div class="panel"><div class="controls"><select id="locusGenome"><option value="">All genomes</option></select><select id="locusFamily"><option value="">All families</option></select><input id="locusSearch" placeholder="Search contig or locus ID"><span class="small" id="locusCount"></span></div><div class="scroll"><table id="locusTable"><thead><tr><th>Assembly</th><th>Contig</th><th>Coordinates</th><th>Strand</th><th>Rfam models</th><th>Raw hits</th><th>Best score</th><th>E-value</th><th>trunc</th><th>olp</th></tr></thead><tbody></tbody></table></div></div>
<h2>4. Family × genome</h2><div class="panel"><p class="small">Two views are provided. One is ordered by assembly accession and the other is grouped by current NCBI labels. The grouped view is for provisional inspection and is not the final taxonomy.</p><div class="controls"><select id="matrixMode"><option value="accession">By assembly accession</option><option value="provisional">Group by current NCBI label</option></select><select id="matrixSpecies"><option value="">All groups</option></select></div><div class="legend"><span><i style="background:#f2f4f7"></i>Absent</span><span><i style="background:#2c7fb8"></i>Complete</span><span><i style="background:#fdae61"></i>Truncated only</span><span><i style="background:#7b3294"></i>Complete + truncated</span></div><div class="heatwrap"><div class="heatlabels" id="heatlabels"></div><div><div id="heathead" class="small"></div><canvas id="heatcanvas"></canvas></div></div><div id="tip"></div></div>
<div class="panel"><h3>Result files</h3><p><a href="rfam_family_presence_absence.tsv">Family presence matrix</a> · <a href="rfam_family_assembly_long.tsv">Family–assembly summary</a> · <a href="rfam_hits_nonredundant.tsv">Nonredundant loci</a> · <a href="rfam_truncated_hits.tsv">Truncated hits</a></p></div></main><script>const D=__DATA__;
const fmt=n=>Number(n||0).toLocaleString(),pct=(a,b)=>b?(100*a/b).toFixed(1)+'%':'0%';
const cards=[['assemblies','Assemblies'],['input_hits','Accepted hits'],['families','Rfam families'],['nonredundant_loci','Coordinate loci'],['truncated_hits','Truncated hits'],['olp_any','Hits with overlap']];document.querySelector('#cards').innerHTML=cards.map(x=>`<div class="card"><b>${fmt(D.summary[x[0]])}</b><span>${x[1]}</span></div>`).join('');
const trunc=[['Complete',D.summary.trunc_no,'#2c7fb8'],["5′ truncated",D.summary.trunc_5prime,'#fdae61'],["3′ truncated",D.summary.trunc_3prime,'#f46d43'],['Both ends truncated',D.summary.trunc_both,'#d73027']],mt=Math.max(...trunc.map(x=>x[1]));document.querySelector('#truncbars').innerHTML=trunc.map(x=>`<div class="barrow"><span>${x[0]}</span><div class="bar"><i style="width:${100*x[1]/mt}%;background:${x[2]}"></i></div><b>${fmt(x[1])} (${pct(x[1],D.summary.input_hits)})</b></div>`).join('');
document.querySelector('#assemblyTable tbody').innerHTML=D.assemblies.map(r=>`<tr><td>${r.assembly}</td><td>${r.species_ncbi||'Unassigned'}</td><td>${r.assembly_level||'Unknown'}</td><td class=num>${fmt(r.accepted_hit_count)}</td><td class=num>${fmt(r.nonredundant_locus_count)}</td><td class=num>${r.family_count}</td><td class=num>${fmt(r.truncated_hit_count)} (${pct(r.truncated_hit_count,r.accepted_hit_count)})</td><td class=num>${fmt(r.overlapping_hit_count)}</td></tr>`).join('');
const fsp={};D.speciesFamily.forEach(r=>(fsp[r.accession]??={})[r.species]=r.present);document.querySelector('#familyTable tbody').innerHTML=D.families.map(r=>`<tr><td>${r.accession}</td><td>${r.family}</td><td>${r.clan}</td><td class=num>${r.assembly_count}/653 (${pct(r.assembly_count,653)})</td><td class=num>${Object.keys(fsp[r.accession]||{}).length}</td><td class=num>${fmt(r.accepted_hit_count)}</td><td class=num>${fmt(r.locus_count)}</td><td class=num>${fmt(r.full_hit_count)}</td><td class=num>${fmt(r.truncated_hit_count)}</td></tr>`).join('');
document.querySelector('#speciesTable thead').innerHTML='<tr><th>Family</th>'+D.species.map(s=>`<th title="${s}">${s}</th>`).join('')+'</tr>';document.querySelector('#speciesTable tbody').innerHTML=D.families.map(f=>`<tr><td>${f.accession} ${f.family}</td>${D.species.map(s=>{let z=D.speciesFamily.find(x=>x.accession===f.accession&&x.species===s),v=z?z.present:0,n=D.speciesCount[s]||1;return `<td title="${v}/${n} assemblies">${v?`${v}/${n}`:'·'}</td>`}).join('')}</tr>`).join('');
function enableTableSort(id){const table=document.querySelector('#'+id);if(!table)return;const headers=Array.from(table.querySelectorAll('thead th'));headers.forEach((th,col)=>{th.classList.add('sortable');th.addEventListener('click',()=>{const body=table.querySelector('tbody');const rows=Array.from(body.querySelectorAll('tr'));const asc=th.dataset.order!=='asc';headers.forEach(h=>{h.dataset.order='';h.classList.remove('asc','desc')});th.dataset.order=asc?'asc':'desc';th.classList.add(asc?'asc':'desc');const value=cell=>{const text=cell.children[col]?.textContent.trim().replace(/,/g,'')||'';const match=text.match(/-?\d+(?:\.\d+)?/);return match?Number(match[0]):text.toLowerCase()};rows.sort((a,b)=>{const x=value(a),y=value(b);let z=typeof x==='number'&&typeof y==='number'?x-y:String(x).localeCompare(String(y));return asc?z:-z});rows.forEach(r=>body.appendChild(r))})})}enableTableSort('assemblyTable');enableTableSort('familyTable');enableTableSort('speciesTable');
const lg=document.querySelector('#locusGenome'),lf=document.querySelector('#locusFamily');D.gids.forEach(x=>lg.insertAdjacentHTML('beforeend',`<option>${x}</option>`));D.fids.forEach(x=>lf.insertAdjacentHTML('beforeend',`<option>${x}</option>`));function renderLoci(){let g=lg.value,f=lf.value,q=document.querySelector('#locusSearch').value.toLowerCase(),a=D.loci.filter(r=>(!g||r.assembly===g)&&(!f||r.accessions.split(';').includes(f))&&(!q||(`${r.locus_id} ${r.contig}`).toLowerCase().includes(q)));document.querySelector('#locusCount').textContent=`${a.length} loci shown`;document.querySelector('#locusTable tbody').innerHTML=a.slice(0,1000).map(r=>`<tr><td>${r.assembly}</td><td>${r.contig}</td><td>${r.start}–${r.end}</td><td>${r.strand}</td><td>${r.accessions}</td><td class=num>${r.raw_hit_count}</td><td class=num>${r.best_score}</td><td>${r['best_E-value']}</td><td>${r.trunc_states}</td><td>${r.olp_states}</td></tr>`).join('')}lg.onchange=lf.onchange=document.querySelector('#locusSearch').oninput=renderLoci;renderLoci();
const colors=['#f2f4f7','#2c7fb8','#fdae61','#7b3294'];let matrixGenomes=[];function drawHeat(){let mode=document.querySelector('#matrixMode').value,sp=document.querySelector('#matrixSpecies').value,ix=D.gids.map((g,i)=>i).filter(i=>!sp||D.gspecies[i]===sp);if(mode==='accession')ix.sort((a,b)=>D.gids[a].localeCompare(D.gids[b]));else ix.sort((a,b)=>(D.gspecies[a]+'|'+D.gids[a]).localeCompare(D.gspecies[b]+'|'+D.gids[b]));matrixGenomes=ix;let c=document.querySelector('#heatcanvas'),w=Math.max(700,ix.length*3),h=D.fids.length*16;c.width=w;c.height=h;c.style.width=w+'px';c.style.height=h+'px';let ctx=c.getContext('2d');D.fids.forEach((f,ri)=>ix.forEach((gi,ci)=>{ctx.fillStyle=colors[D.states[D.gids[gi]+'|'+f]||0];ctx.fillRect(ci*3,ri*16,3,15)}));document.querySelector('#heatlabels').innerHTML=D.families.map(r=>`<div class="heatlabel" title="${r.accession} ${r.family}">${r.accession} ${r.family}</div>`).join('');document.querySelector('#heathead').textContent=`${ix.length} genomes × ${D.fids.length} families`};D.species.forEach(s=>document.querySelector('#matrixSpecies').insertAdjacentHTML('beforeend',`<option>${s}</option>`));document.querySelector('#matrixMode').onchange=drawHeat;document.querySelector('#matrixSpecies').onchange=drawHeat;drawHeat();const canvas=document.querySelector('#heatcanvas'),tip=document.querySelector('#tip');canvas.onmousemove=e=>{let r=canvas.getBoundingClientRect(),ci=Math.floor((e.clientX-r.left)/(r.width/canvas.width)/3),ri=Math.floor((e.clientY-r.top)/(r.height/canvas.height)/16);if(ci<0||ci>=matrixGenomes.length||ri<0||ri>=D.fids.length){tip.style.display='none';return}let g=D.gids[matrixGenomes[ci]],f=D.fids[ri],st=D.states[g+'|'+f]||0;tip.innerHTML=`<b>${g}</b><br>${f}<br>State:${['Absent','Complete','Truncated only','Complete + truncated'][st]}`;tip.style.display='block';tip.style.left=e.clientX+12+'px';tip.style.top=e.clientY+12+'px'};canvas.onmouseleave=()=>tip.style.display='none';</script></body></html>'''
    out.write_text(page.replace("__DATA__", blob).replace("__ASSEMBLY_PLOT__", assembly_plot).replace("__FAMILY_PLOT__", family_plot), encoding="utf-8")
    print(out)

if __name__ == "__main__":
    main()
