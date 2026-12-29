"""Check the sequence labels against public records and measure exact reference matches."""
from draw import *
from envrna import sequences
import array

def check(root,blind,panel,tax):
    samples=sources()
    named={int(x['taxid']) for x in samples}
    # Independent path walk over the original NCBI dump.
    ranks=['genus','family','class']
    parent=array.array('I',[0])*6000000
    level=bytearray(len(parent))
    for line in (tax/'nodes.dmp').open():
        i,p,k,_=line.split('|',3)
        i=int(i)
        parent[i]=int(p)
        if k.strip() in ranks:level[i]=1+ranks.index(k.strip())
    for r in samples:
        k=int(r['taxid'])
        path={}
        while k>1:
            if level[k]:path[ranks[level[k]-1]]=str(k)
            k=parent[k]
        require(k==1 and all(r[a]==path.get(a) for a in ranks),'Taxonomy changed')
    known=banned()
    q=dict(sequences(blind/'query.fa'))
    rows=list(read(blind/'truth.tsv'))
    seen=set()
    probes=collections.defaultdict(list)
    for e in samples:
        if e['role']!='query':continue
        data=[r for r in rows if r['assembly']==e['assembly']]
        require(len(data)==240,'Per-source draw')
        targets={r['protein']:r for r in data}
        for k,h,a,s,pep in coding(root,e):
            if a not in targets:continue
            r=targets.pop(a)
            require(k==r['locus'] and a not in known and k not in known and all(r[x]==e[x] for x in ranks+['taxid']),'Identity overlap or mismatch')
            known.update([k,a])
            raw=s[int(r['start']):int(r['end'])]
            seq=q[r['id']]
            require(seq==(raw if r['strand']=='+' else rc(raw)) and min(seq,rc(seq)) not in seen,'Query identity')
            seen.add(min(seq,rc(seq)))
            # Check either orientation at the nucleotide level against the full panel.
            for z in [seq,rc(seq)]:
                for j in range(32):probes[z[j:j+18]].append((j,z,r['id']))
        require(not targets,'Unverified loci')
    require(len(q)==len(seen)==len(rows)==5760,'Universe')
    for trial in '12':
        r=[x for x in rows if x['trial']==trial]
        require(r==list(read(blind/trial/'truth.tsv')) and dict(sequences(blind/trial/'pool.fa'))=={x['id']:q[x['id']] for x in r},'Wrong pool')
    panelmeta=json.loads((panel/'panel.json').read_text())
    for f,h in panelmeta['outputs'].items():require(digest(panel/f)==h,'Reference hash')
    exact=set()
    for k,s in sequences(panel/'broad.fna'):
        for i in range(0,len(s)-17,32):
            for j,w,id in probes.get(s[i:i+18],()):
                if i>=j and s.startswith(w,i-j):exact.add(id)
    return dict(trials=2,queries=len(q),distinct_assemblies=len(samples),nodes=digest(tax/'nodes.dmp'),
                excluded_prior_ids=True,exact_nt=sorted(exact),sources=digest(HERE9/'sources.tsv'),panel=digest(panel/'panel.json'))
if __name__=='__main__':print(json.dumps(check(*map(Path,sys.argv[1:])),indent=2))
