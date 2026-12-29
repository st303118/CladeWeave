"""Pair each protein decision with nucleotide evidence and retain all lower tiers."""
import csv
import gzip
import html
from collections import Counter
from itertools import zip_longest

from confidence import references,alignment,dna,decide,NT_FIELDS,TIERS
from envrna import write_tsv,read_text
from nucleotide import records
from search import require


def integrate(stage,nt,meta,tree,target):
    refs,composition=references(nt,tree,meta['sequences'])
    stats={k:Counter() for k in ['tier','lineage','reason','nt_reason','target_tiers']}
    tiers=Counter()
    seen=0
    matched=0
    stats['nt_references']=composition
    source=stage/'protein_evidence.tsv.gz'
    source_old=stage/'target_matches.tsv'
    if target:source_old.rename(stage/'protein_target_matches.tsv')
    (stage/'evidence.tsv.gz').rename(source)
    with read_text(source) as prot,gzip.open(stage/'evidence.tsv.gz','wt',compresslevel=3,newline='') as out, \
         (stage/'target_matches.tsv').open('w',newline='') as focus:
        proteins=csv.reader(prot,delimiter='\t')
        header=next(proteins)
        ix={name[5:]:i for i,name in enumerate(header) if name.startswith('info:')}
        output=csv.writer(out,delimiter='\t',lineterminator='\n')
        output.writerow(header[:2]+['call:combined','info:tier','info:candidate','info:decision',
                        'info:protein_call','info:nt_call']+['info:nt_'+k for k in NT_FIELDS]+header[3:])
        tw=csv.writer(focus,delimiter='\t',lineterminator='\n')
        tw.writerow(['transcript_id','length_nt','target','sources'])
        for r,item in zip_longest(proteins,records(nt)):
            require(r and item and len(r)==len(header),'Input lengths differ')
            ident,length,raw=item
            require(ident==r[0] and length==int(r[1]),'Nucleotide and protein query order differs')
            seen+=1
            matched+=bool(raw)
            info={k:r[i] for k,i in ix.items()}
            nt_call,detail,best=dna([alignment(h,refs) for h in raw],tree)
            candidate,tier,why=decide(r[2],info,nt_call,detail,best,tree)
            final=candidate if tier in TIERS[:2] else 'unresolved'
            stats['tier'][tier]+=1
            stats['lineage'][final]+=1
            stats['reason'][why]+=1
            stats['nt_reason'][detail['state']]+=1
            tiers[candidate or 'unresolved',tier]+=1
            output.writerow(r[:2]+[final,tier,candidate,why,r[2],nt_call]+
                            [detail.get(k,'') for k in NT_FIELDS]+r[3:])
            if target:
                sources=[]
                if target in info['near_groups'].split(';'):sources.append('protein')
                if target in detail.get('group_window','').split(';'):sources.append('nucleotide')
                if sources:tw.writerow([ident,length,target,';'.join(sources)])
                if candidate==target:stats['target_tiers'][tier]+=1
    if not target:source_old.unlink()
    require(seen==meta['queries'] and matched==meta['matched'],'Incomplete nucleotide accounting')
    write_tsv(stage/'tiers.tsv',['candidate',*TIERS,'profile_total'],
              ([g]+[tiers[g,k] for k in TIERS]+[sum(tiers[g,k] for k in TIERS[:2])]
               for g in sorted({g for g,tier in tiers})))
    return stats


def overview(stage,stats,protein_stats,modes,target,db,meta):
    total=sum(stats['tier'].values())
    links=' · '.join(f'<a href="{m}/report.html">{m.capitalize()} profile</a>' for m in modes)
    out=['''<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Lineage evidence</title>
<style>body{font:16px/1.52 system-ui;margin:3% auto;max-width:930px;padding:0 5%;color:#173344}
nav{padding:1rem;background:#e8f5f1}a,small{color:#066458}table{border-collapse:collapse;width:100%}
th,td{text-align:right;padding:.42rem;border-bottom:1px solid #d4e3ea}
th:first-child,td:first-child{text-align:left}section{overflow:auto}h2{margin-top:2rem;font-size:1.22rem}</style>
<main><small>ENVIRONMENTAL RNA-SEQ / PROTEIN AND NUCLEOTIDE EVIDENCE</small><h1>Lineage assignments</h1>''',
         f'<p>{total:,} transcripts · {db:,} protein records · {meta["sequences"]:,} nucleotide references</p>',
         '<nav>'+links+' · <a href="evidence.tsv.gz">All transcripts</a> · <a href="tiers.tsv">Tier counts</a> · <a href="run.json">Run record</a></nav>',
         f'<p>{total-stats["lineage"]["unresolved"]:,} transcripts enter the profiles with candidate lineages. '
         'Profiles pool tentative and unresolved transcripts under unresolved. All sequences remain in the catalog.</p>']
    if target:
        n=stats['lineage'][target]
        out.append(f'<p>Focal group · {html.escape(target)} · {n:,} in profile, '
                   f'{stats["target_tiers"]["tentative"]:,} tentative. <a href="target_matches.tsv">All target evidence</a></p>')
    out.append('''<p>Corroborated calls have strong, overlapping protein and nucleotide support.
Supported calls have agreement or one strong source. Tentative calls fall below the reporting rule.
The two searches can match the same gene from the same organism. Tiers describe the evidence, not probabilities of origin.</p>
<section><table>''')
    with (stage/'tiers.tsv').open() as f:
        for i,r in enumerate(csv.reader(f,delimiter='\t')):
            tag='td' if i else 'th'
            out.append('<tr>'+''.join(f'<{tag}>'+html.escape(f'{int(v):,}' if i and j else v.replace('_',' '))+f'</{tag}>' for j,v in enumerate(r))+'</tr>')
    out.append('</table></section><p>The profile total in this table counts only the two upper tiers. A blank candidate is shown as unresolved.</p>')
    for title,values in [('Combined decisions',stats['reason']),('Protein search',protein_stats['reason']),
                         ('Nucleotide search',stats['nt_reason']),('Reference function links',protein_stats['xref'])]:
        if not values:continue
        out.append('<h2>'+title+'</h2><table><tr><th>Evidence</th><th>Transcripts</th><th>Share</th></tr>')
        for label,c in values.most_common():
            out.append(f'<tr><td>{html.escape(label.replace("_"," "))}</td><td>{c:,}</td><td>{100*c/total:.2f}%</td></tr>')
        out.append('</table>')
    out.append('<p>Functional links describe the top protein. They may overlap and do not establish activity in this sample. '
               '<a href="subjects.tsv.gz">Protein competitors</a></p></main></html>')
    (stage/'index.html').write_text('\n'.join(out))
