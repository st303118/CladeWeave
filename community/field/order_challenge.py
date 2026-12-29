"""A disjoint, order-annotated challenge. This is a deliberately enriched sample."""
from field_data import *
def collect(root,tax,out):
    sample=de.load(HERE/'evidence/sample.json')
    names=['fna','taxonomy.tsv']
    fa,tsv=[root/(p+'.part') for p in names]
    for p in (fa,tsv):require(digest(p)==sample['downloads'][p.name][1],'Wrong public file')
    for k,h in sample['taxonomy'].items():require(digest(tax/k)==h,'Taxonomy version')
    excluded={int(r['id'][1:]):r['sha256'] for r in read(HERE/'evidence/labels.tsv')}
    tree=de.Tree(tax)
    candidates=collections.defaultdict(dict)
    for block in lines([tsv]):
        for line in block.splitlines():
            if line.startswith(b'geneID'):continue
            g,t,name,rank,_=line.decode().split('\t',4)
            k=int(g)
            if not (PLAN['field_start']<=k<=PLAN['field_end']) or k in excluded:continue
            group=tree.label(int(t))
            o=tree.ancestor(t,'order')
            if not o or group not in ['stramenopiles','animals','alveolates']:continue
            candidates[group][k]=[t,name,rank,group,str(tree.ancestor(t,'class') or ''),str(o),str(tree.ancestor(t,'phylum') or '')]
        if int(g)>PLAN['field_end']:break
    selected={}
    for group,rows in candidates.items():
        ids=sorted(rows,key=lambda k:hashlib.sha256(('order-v1/'+str(k)).encode()).digest())
        for k in (ids if group=='stramenopiles' else ids[:1000]):selected[k]=rows[k]
    seen=set(excluded.values())
    table=[]
    with staging(out) as tmp:
        with (tmp/'query.fa').open('w') as f:
            k=None
            for chunk in lines([fa]):
                for line in chunk.splitlines():
                    if line.startswith(b'>'):
                        if k in selected:
                            s=b''.join(seq).upper()
                            require(re.fullmatch(b'[ACGTN]+',s),'Base check')
                            h=hashlib.sha256(s).hexdigest()
                            row=selected.pop(k)
                            if h not in seen:
                                seen.add(h)
                                table.append(['u'+str(k),len(s),h,*row])
                                f.write('>u'+str(k)+'\n'+s.decode()+'\n')
                        k=int(line.split(b'.')[-1])
                        seq=[]
                    else:seq.append(line)
        require(not selected,'Incomplete input')
        write_tsv(tmp/'labels.tsv',['id','nt','sha256','taxid','name','rank','lineage','class','order','phylum'],table)
        de.save(tmp/'enriched.json',dict(sources={g:len(v) for g,v in candidates.items()},total=len(table),
                                      outputs={p.name:digest(p) for p in tmp.iterdir()}))
if __name__=='__main__':collect(*map(Path,sys.argv[1:]))
