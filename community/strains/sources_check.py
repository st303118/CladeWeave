"""Check query coordinates against the public source files independently of the draw."""
from data import *
from collections import Counter,defaultdict

def check(root,blind,holdout=False):
    info=json.loads((blind/'public.json').read_text())
    require(info['sources']==digest(catalog(holdout)),'Accession table changed')
    seq=dict(sequences(blind/'query.fa'))
    pool=dict(sequences(blind/'pool.fa'))
    masks=defaultdict(list)
    with (blind/'mask.tsv').open() as f:
        for k,v in csv.reader(f,delimiter='\t'):masks[k].append(v)
    groups=defaultdict(dict)
    ban=prior(holdout)
    seen=set()
    species=Counter()
    quals=Counter()
    for row in read(blind/'truth.tsv'):
        q=row['id']
        require(q not in seen and int(row['length_nt'])==len(seq[q]),'Sequence ID')
        seen.add(q)
        s=seq[q] if row['strand']=='+' else rc(seq[q])
        if row['region']=='chimera':
            a,b=s[:360],s[360:]
            doses=[(row,a),(dict(zip('assembly taxid species genus lineage role locus protein start end'.split(),row['second'].split('|'))),b)]
            require(q not in pool and len(s)==720 and row['genus']!=doses[1][0]['genus'],'Chimera included')
        else:
            require(pool[q]==seq[q] and not row['second'],'DE pool')
            doses=[(row,s)]
            species[row['species'],row['region']]+=1
        require(masks[q]==[tr(part).rstrip('*') for d,part in doses],'Incorrect mask')
        for d,part in doses:
            require(d['locus'] not in ban and d['protein'] not in ban,'Locus or protein reused')
            ban.update([d['locus'],d['protein']])
            groups[d['assembly']][d['protein']]=(d,part)
    require(len(seen)==len(seq)==len(masks)==4880 and len(pool)==4800,'Size')
    require(len(species)==40 and all(v=={'intact':160,'partial':80}[t] for (k,t),v in species.items()),'Balance')
    refs=set()
    ids=set()
    for e in read(catalog(holdout)):
        require(e['sample'] not in ids and e['sample'],'BioSample')
        ids.add(e['sample'])
        asm=e['assembly']
        require(digest(source(root,e,'cds'))==info['cds'][asm],'Content')
        if e['role'] in ('anchor','strain'):
            refs.add(e['species'])
            continue
        require((e['species'] in refs)==(e['role']=='represented'),'Panel membership')
        todo=groups.pop(asm)
        require(len(todo)==248,'Per-source records')
        for locus,name,acc,nt,_ in coding(root,e):
            if acc in todo:
                d,s=todo.pop(acc)
                require(d['locus']==locus and all(d[k]==e[k] for k in 'taxid species role genus lineage'.split()),'Taxon or locus')
                require(s==nt[int(d['start']):int(d['end'])],'Source sequence')
                quals[e['role']]+=1
        require(not todo,'Incomplete query audit')
    require(not groups and len(refs)==11,'Panel size')
    return dict(checked_source_segments=quals,assemblies=len(ids),queries=len(seq),unique_de_templates=len({min(s,rc(s)) for s in pool.values()}),prior_locus_accession_overlap=0,query_sha256=digest(blind/'query.fa'))
if __name__=='__main__':print(json.dumps(check(*map(Path,sys.argv[1:3]),holdout=sys.argv[3:]==['--heldout']),indent=2))
