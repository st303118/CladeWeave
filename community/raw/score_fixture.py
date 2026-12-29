"""Link assembled artificial contigs back to their sources independently of taxonomy."""
from collections import Counter, defaultdict
from pathlib import Path
import sys
from fixture import ROOT, reverse
import lineage_de as de
from search import require, digest
from envrna import sequences,write_tsv
from raw_quant import FINAL, checked, validate


def words(s):
    for i in range(len(s)-30):
        w=s[i:i+31]
        yield min(w,reverse(w))


def score(controls,run,out):
    a=run/'assembly'
    assembly=checked(a)
    q=validate(a,run/'quant')
    analysis=run/'analysis'
    stats=de.load(analysis/'analysis.json')
    require(all(digest(analysis/k)==h for k,h in stats['outputs'].items()),'Altered results')
    truth={r['source']:r for r in de.table(controls/'truth.tsv')}
    lookup={}
    for name,r in truth.items():
        for word in words(r['sequence']):
            require(lookup.setdefault(word,name)==name,'Nonunique truth sequence')
    data={r['id']:r for r in de.table(analysis/'ranks/assignments.tsv')}
    counts=Counter()
    rows=[]
    result={}
    for mode in ('focal','exploratory'):
        result[mode]={(r['id'],r['method']):r for r in de.table(analysis/mode/'de.tsv')}
    for i,(k,s) in enumerate(sequences(a/FINAL),1):
        votes=Counter(lookup[w] for w in words(s) if w in lookup)
        require(len(votes)==1 and sum(votes.values())>=.8*(len(s)-30), 'Mixed or untraceable control contig')
        name=next(iter(votes))
        counts[name]+=1
        r=truth[name]
        row=data.pop(k)
        require(not row['class'] or (row['class']==r['class'] and r['reference']=='1'), 'Wrong class')
        pair=[]
        for mode in ('focal','exploratory'):
            for method in ('QL','Wald'):
                test=result[mode].pop((k,method),None)
                if test:
                    require(row['channel']=='primary' and row['class']==test['taxid'] and
                            (mode=='exploratory' or test['taxid']=='9000011'), 'Incorrect testing family')
                    pair.extend([test['log2FoldChange'],test['report_bh']])
                else:pair.extend(['',''])
        rows.append([i,name,r['class'],r['reference'],r['effect'],len(s),sum(votes.values()),row['channel'],row['class'],*pair])
    require(not data and not any(result.values()),'Unmatched rows')
    out.mkdir()
    write_tsv(out/'controls.tsv','row source truth_class in_panel expected_log2FC length shared_words channel class'.split()+
              [m+'_'+test+'_'+metric for m in ('focal','exploratory') for test in ('QL','Wald') for metric in ('lfc','bh')],rows)
    for path in (a/'qc.tsv',run/'quant/quant.tsv'):
        (out/path.name).write_bytes(path.read_bytes())
    de.save(out/'controls.json',dict(unassembled=sorted(truth.keys()-counts.keys()),distinct_sources=len(counts),
                 final=assembly['final'],runs=q['samples'],tested=stats['analyses'],matched_tests=stats['matching_target_tests'],
                 assembly_source=assembly['sources'],quant_source=q['source'],workflow_source=stats['inputs']['raw_workflow.py'],
                 fixture=digest(Path(__file__).with_name('fixture.py')),truth=digest(controls/'truth.tsv'),table=digest(out/'controls.tsv')))


if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('Usage: score_fixture.py controls run fresh_directory')
    score(*map(Path,sys.argv[1:]))
