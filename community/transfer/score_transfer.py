"""Score both paired runs by species split with counts for each evidence channel."""
from pathlib import Path
import csv, json, gzip, sys
from collections import Counter, defaultdict
from itertools import zip_longest
from fractions import Fraction
from prepare import sources
from search import digest,require,staging
from assess_recovery import compare
from envrna import write_tsv,role
import transfer

HERE=Path(__file__).resolve().parent
UNKNOWN='unresolved'
METHODS=['base_upper','previous','broad_upper','broad_sensitive','retained','recovered','additional','paired']


def read(path):
    with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as src:
        yield from csv.DictReader(src,delimiter='\t')


def check(root,profile,plan):
    m=json.loads((root/'panel/panel.json').read_text())
    audit=json.loads((root/'audit.json').read_text())
    run=json.loads((profile/'transfer.json').read_text())
    require(audit['sha256']==digest(root/'panel/panel.json') and audit['exact_overlaps']==0
            and audit['distinct_loci']==10000 and audit['queries']==run['queries']==19800
            and m['sources_sha256']==digest(HERE/'sources.tsv') and m['mode']=='challenge','Missing source audit')
    require(run['rule_sha256']==digest(Path(transfer.__file__)) and run['mode']=='both'
            and run['target']==plan['target'],'Wrong method')
    for f,h in run['files'].items():require(digest(profile/f)==h,'Output changed')
    for arm in ['base','broad']:
        rec=json.loads((root/arm/'run.json').read_text())
        h=m['outputs']
        require(rec['input_sha256']['fasta']==h['queries.fa']==digest(root/'panel/queries.fa')
                and digest(root/'panel/truth.tsv')==h['truth.tsv']
                and rec['db']['source_sha256']==h[arm+'.faa'] and rec['nt_search']['reference']==h[arm+'.fna']
                and digest(root/arm/'run.json')==run['original' if arm=='base' else 'expanded'],'Wrong test')
    require(set(plan['development']).isdisjoint(plan['confirmation']) and
            set(plan['development']+plan['confirmation'])=={int(r['taxid']) for r in sources() if r['use']=='test'},'Split')


def calls(root,profile,plan):
    check(root,profile,plan)
    truth={r['id']:r for r in read(root/'panel/truth.tsv')}
    counters=Counter()
    rec=iter(read(profile/'recovered.tsv.gz'))
    pairs=zip_longest(compare(root/'base',root/'base_sensitive'), compare(root/'broad',root/'broad_sensitive'),
                      read(profile/'decisions.tsv.gz'))
    for left,right,r in pairs:
        require(left and right and r,'Unpaired catalogs')
        a,old,prev,rule=left
        b,broad,expanded,expanded_rule=right
        key=r['transcript_id']
        require(key==a['transcript_id']==b['transcript_id'] and old==r['original_profile'] and
                broad==r['expanded_profile'] and r['original_recovery']==rule and r['expanded_recovery']==expanded_rule,
                'Profile and catalog disagree')
        g,ch=r['lineage'],r['channel']
        require(transfer.decide(dict(a,**{'call:combined':old}),dict(b,**{'call:combined':broad}))==
                (g,ch,r['reason']),'Cannot reproduce assignment')
        counters[ch,g]+=1
        if ch=='recovered':
            other=next(rec,{})
            require(all(other.get(k)==v for k,v in r.items()) and old==UNKNOWN,'Recovery channel error')
        if ch=='original':require(old==g and g!=UNKNOWN,'Upper tier changed')
        labels=[old,prev,broad,expanded,g if ch=='original' else UNKNOWN,
                g if ch=='recovered' else UNKNOWN,g if ch=='recovered' and prev==UNKNOWN else UNKNOWN,g]
        yield truth.pop(key),r,dict(zip(METHODS,labels))
    require(not truth and next(rec,None) is None,'Incomplete decisions')
    for mode in ('focal','exploratory'):
        stats=Counter()
        for row in read(profile/(mode+'.tsv')):
            require(row['role']==role(row['lineage'],plan['target'] if mode=='focal' else None),'Incorrect role')
            stats[row['channel'],row['lineage']]+=int(row['transcripts'])
        require(stats==counters,'Mode count mismatch')


def pc(a,b):
    return round(100*a/b,4) if b else ''


def metrics(counts,group='ALL'):
    den=sum(n for (x,y),n in counts.items() if group in ('ALL',x))
    correct=sum(n for (x,y),n in counts.items() if x==y and group in ('ALL',x))
    called=sum(n for (x,y),n in counts.items() if y!=UNKNOWN and group in ('ALL',y))
    abstain=sum(n for (x,y),n in counts.items() if y==UNKNOWN and group in ('ALL',x))
    return [den,correct,den-correct-abstain,abstain,called,called-correct,pc(correct,den),pc(correct,called)]


def gate(table,target):
    checks={}
    for sample in ('coding','short'):
        for group in ('ALL',target):
            old,new=[table[sample,m,group] for m in ('previous','paired')]
            checks[sample+'_'+group+'_precision']=bool(old[4] and new[4] and
                 Fraction(new[1],new[4])>=Fraction(old[1],old[4]))
            if group=='ALL':checks[sample+'_recall']=new[1]>old[1]
    for sample,group in [('outside','ALL'),('shuffled','ALL'),('absent',target)]:
        if (sample,'previous',group) in table:
            checks[sample+'_false_calls']=table[sample,'paired',group][5]<=table[sample,'previous',group][5]
    return checks


def score(root,profile,split,out):
    plan=json.loads((HERE/'protocol.json').read_text())
    require(split in ('development','confirmation','all'),'Choose split')
    selected=set(plan[split] if split!='all' else plan['development']+plan['confirmation'])
    target=plan['target']
    names={r['taxid']:r['organism'] for r in sources()}
    rows=[]
    sets=defaultdict(Counter)
    taxa=defaultdict(Counter)
    transitions=Counter()
    for t,r,labels in calls(root,profile,plan):
        if int(t['taxid']) not in selected:continue
        x,s=t['origin'],t['sample']
        rows.append([t['id'],s,t['taxid'],t['locus'],t['accession'],x,*labels.values(),r['channel'],r['reason']])
        for sample in ([s,'coding'] if s in plan['primary_queries'] else [s]):
            for m,y in labels.items():
                sets[sample,m][x,y]+=1
                taxa[sample,t['taxid'],x,m][x,y]+=1
            def fate(g):return 'unresolved' if g==UNKNOWN else 'correct' if g==x else 'wrong'
            transitions[sample,fate(labels['previous']),fate(labels['paired']),r['channel'],r['reason']]+=1
    table={}
    for (sample,method),pairs in sorted(sets.items()):
        for group in sorted({'ALL',target}|{x for x,y in pairs}|{y for x,y in pairs if y!=UNKNOWN}):
            stats=metrics(pairs,group)
            if sample in ('outside','shuffled'):stats[-2:]=['','']
            table[sample,method,group]=stats
    checks=gate(table,target)
    if split=='confirmation':
        require(len(checks)==9,'Missing confirmation controls')
    with staging(out) as stage:
        cols='true_n correct wrong unresolved predictions false_positives recall_pct precision_pct'.split()
        write_tsv(stage/'metrics.tsv',['sample','method','group']+cols,([*k,*v] for k,v in table.items()))
        write_tsv(stage/'species.tsv',['sample','taxid','species','origin','method']+cols,
            ([s,t,names[t],x,m,*metrics(v)[:6],*(metrics(v)[6:] if s not in ('outside','shuffled') else ['',''])]
            for (s,t,x,m),v in sorted(taxa.items())))
        write_tsv(stage/'transitions.tsv','sample previous paired channel reason n'.split(),
                  ((*k,v) for k,v in sorted(transitions.items())))
        write_tsv(stage/'predictions.tsv','id sample taxid locus accession origin'.split()+METHODS+['channel','reason'],rows)
        record=dict(split=split,species=sorted(selected),queries=len(rows),checked_catalogs=8,checks=checks,
                    protocol_sha256=digest(HERE/'protocol.json'),method=json.loads((profile/'transfer.json').read_text()),
                    code=digest(Path(__file__)),panel=digest(root/'panel/panel.json'),audit=digest(root/'audit.json'),
                    scores={p.name:digest(p) for p in stage.iterdir()})
        (stage/'checks.json').write_text(json.dumps(record,indent=2,sort_keys=True)+'\n')
    print(split,len(rows),checks)
    for (s,m,g),v in table.items():
        if g in ('ALL',target) and s in ('coding','short','outside','rare','absent','shuffled') and m in ('previous','paired','additional'):
            print(s,m,g,*v)


if __name__=='__main__':
    root,profile,split,out=sys.argv[1:]
    score(Path(root),Path(profile),split,Path(out))
