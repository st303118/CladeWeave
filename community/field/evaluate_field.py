"""Score distinct natural transcripts separately from known coding sequences."""
from expression import *
from evaluate_lineage import ratio
from collections import Counter,defaultdict

PANELS=('ocean','omit','diverse')
RANKS=('lineage','order','class','phylum')
def references(panel):
    folder=E/panel
    meta=de.load(folder/'panel.json')
    if panel=='diverse':
        require(digest(folder/'panel.json')==digest(L.parent/'origin/results/panel.json'),'Community references')
        classes=de.load(folder/'classes.json')
        require(set(classes)==set(meta['outputs']),'Reference files')
        for k,counts in classes.items():
            require(sum(counts.values())==meta['counts']['_'.join(k.split('.')[::-1])],'Reference tally')
        return set().union(*[set(v) for v in classes.values()])-{'unranked'}
    original=de.load(BASE/'panel.json')
    if panel in ('ocean','intact'):require(original==meta,'Reference change')
    else:
        require(meta['original']==original['outputs'] and set(meta['omitted'])==set(PLAN['exclude_class']),'Parent reference')
        for arm in ['base','broad']:
            x=meta['classes'][arm]
            require(sum(x['before'].values())==original[arm] and set(meta['omitted'])<=set(x['before'])
                and x['after']=={k:v for k,v in x['before'].items() if k not in meta['omitted']},'Incorrect removal')
    ref={r['class'] for r in read(L/'sources.tsv') if r['role']!='query'}
    return ref if panel in ('ocean','intact') else ref-set(meta['omitted'])

def check_channels(pred):
    for r in pred.values():
        require(r['channel'] in {'primary','unresolved','recovery_only','coding'} and
            (r['channel']=='recovery_only')==bool(r['recovery_only']),'Recovery mismatch')
        require((r['channel']=='primary')==(r['lineage']!='unresolved'),'Inconsistent primary call')
        require(r['channel']=='primary' or all(not r[k] for k in de.RANKS),'Secondary rank')

def calls(panel,natural,controls):
    folder=E/panel
    pred=unique(folder/'assignments.tsv')
    run=de.load(folder/'run.json')
    require(run['output']==digest(folder/'assignments.tsv') and run['profile']==digest(folder/'origin.json') and
        run['source']==digest(L.parents[1]/'lineage_de.py') and run['queries']==len(pred),'Bad rank record')
    m=de.load(folder/'origin.json')
    require(m['inputs']['fasta']==run['fasta'] and m['mode']=='both' and m['target']==PLAN['field_target'],'Run mismatch')
    sample=de.load(E/'sample.json')
    if panel in ('intact','minus'):
        x=de.load(E/'enriched.json')
        require(x['total']==len(pred) and x['outputs']['labels.tsv']==digest(E/'order_labels.tsv')
                and x['outputs']['query.fa']==run['fasta'],'Order challenge')
    elif panel!='omit':require(run['fasta']==sample['products']['query.fa'],'Queries differ')
    for k in ['merged','nodes']:require(run['taxonomy'][k]==sample['taxonomy'][k+'.dmp'],'Tree mismatch')
    require(list(pred)==list(natural)+(list(controls) if panel=='omit' else []),'Query list')
    modes=de.load(folder/'modes.json')
    for arm in ('base','broad'):
        a,b,c=[modes[arm+'_'+mode] for mode in ('exploratory','stramenopiles','green_plants')]
        require(a==b==c and a['checked']==len(pred) and m['inputs'][arm]==a['run'],'Mode check failed')
    check_channels(pred)
    field={k:pred[k] for k in natural}
    if panel in ('diverse','intact','minus'):return field,{}
    ctrl={k:pred[k] for k in controls} if panel=='omit' else unique(BASE/'assignments.tsv')
    require(list(ctrl)==list(controls),'Unexpected control order')
    check_channels(ctrl)
    return field,ctrl

def subsets(truthset,ref):
    known=[k for k,r in truthset.items() if r['class']]
    yield 'all',list(truthset)
    yield 'class_absent',[k for k in known if truthset[k]['class'] not in ref]
    yield 'class_present',[k for k in known if truthset[k]['class'] in ref]
    yield 'class_unknown',[k for k,r in truthset.items() if not r['class']]
    for cl in sorted(set(PLAN['exclude_class'])|{truthset[k]['class'] for k in known}):
        yield 'class_'+cl,[k for k in known if truthset[k]['class']==cl]

def compare_group(panel,name,keys,labels,pred):
    channels=Counter(pred[k]['channel'] for k in keys)
    focal=PLAN['field_target']
    assigned=[i for i in keys if pred[i]['channel']=='primary']
    keep=[i for i in assigned if pred[i]['lineage']==focal]
    have=[i for i in keys if labels[i]['lineage']==focal]
    tp=len(set(keep)&set(have))
    conflict=sum(bool(labels[i]['lineage']) and labels[i]['lineage']!=focal for i in keep)
    yield dict(panel=panel,subset=name,n=len(keys),primary=channels['primary'],coding=channels['coding'],
          recovery=channels['recovery_only'],unresolved=channels['unresolved'],focal_reference=len(have),
          focal_called=len(keep),focal_agree=tp,focal_disagree=conflict,focal_unscored=len(keep)-tp-conflict)
    for rank in RANKS:
        scored=[i for i in keys if labels[i][rank]]
        yes=[i for i in assigned if pred[i][rank]]
        matched=[i for i in yes if labels[i][rank]]
        same=sum(labels[i][rank]==pred[i][rank] for i in matched)
        conflict=sum(1 for i in yes if not labels[i][rank] and labels[i]['lineage']
                     and pred[i]['lineage']!=labels[i]['lineage'])
        yield dict(panel=panel,subset=name,rank=rank,n=len(keys),reference=len(scored),calls=len(yes),
          comparable=len(matched),agree=same,disagree=len(matched)-same,no_label=len(yes)-len(matched),no_label_broad_conflict=conflict,
          fraction_agree=ratio(same,len(matched)),fraction_retrieved=ratio(same,len(scored)))

def libraries(natural):
    m=de.load(E/'sample.json')
    require(m['downloads']==de.load(HERE/'downloads.json') and len(natural)==m['unique'],'Source ranges')
    for k in ['labels.tsv','libraries.tsv']:require(digest(E/k)==m['products'][k],'Source table')
    samples=defaultdict(set)
    for r in read(E/'libraries.tsv'):
        name,k=r['sample'],r['id']
        require(k not in samples[name] and 0<float(r['occurrence'])<1 and k in natural,'Bad occurrence')
        samples[name].add(k)
    require(list(samples)==PLAN['samples'] and set().union(*samples.values())==set(natural),'Sample list')
    for name,ids in samples.items():
        require(len(ids)==min(PLAN['field_per_sample'],m['available'][name]),'Sample draw')
        yield name,sorted(ids)

def evaluate(out,panels=PANELS):
    controls={r['id']:r for r in truth()}
    natural=unique(E/'labels.tsv')
    libs=list(libraries(natural))
    score=defaultdict(list)
    models=[]
    exclude=set(de.load(BASE/'source.audit.json')['exact_nt'])
    for panel in panels:
        ref=references(panel)
        field,ctrl=calls(panel,natural,controls)
        if panel=='diverse':
            counts=de.load(E/panel/'classes.json')
            byclass=Counter(a['class'] for a in natural.values() if a['class'])
            for cl,num in byclass.most_common():
                names=Counter(x['name'] for x in natural.values() if x['class']==cl and x['rank']=='class')
                assigned=[k for k,r in field.items() if natural[k]['class']==cl and r['channel']=='primary']
                score['reference_coverage'].append(dict(class_id=cl,example_label=names.most_common(1)[0][0] if names else '',
                    transcripts=num,protein=counts['broad.faa'].get(cl,0),nucleotide=counts['broad.fna'].get(cl,0),primary=len(assigned),
                    scorable=sum(bool(natural[k]['lineage']) for k in assigned),agree=sum(natural[k]['lineage']==field[k]['lineage'] for k in assigned)))
            for k,v in field.items():
                for rank in ['order','class','phylum']:
                    label=natural[k]
                    if v[rank] and not label[rank] and label['lineage'] and label['lineage']!=v['lineage']:
                        score['unscored_conflicts'].append(dict(id=k,rank=rank,assigned=v[rank],called=v['lineage'],
                            external=label['lineage'],external_taxid=label['taxid']))
        for stem,labels,pred,extra in [('natural',natural,field,libs),('control',controls,ctrl,[('nonidentical',[k for k in controls if k not in exclude])])]:
            if not pred:continue
            for n,keys in [*subsets(labels,ref),*extra]:
                channel,*stats=compare_group(panel,n,keys,labels,pred)
                score[stem+'_channels'].append(channel)
                score[stem+'_ranks'].extend(stats)
            for k,r in pred.items():
                for rank in RANKS:
                    if r['channel']=='primary' and r[rank] and labels[k][rank] and r[rank]!=labels[k][rank]:
                        score[stem+'_disagreements'].append(dict(panel=panel,id=k,rank=rank,reference=labels[k][rank],
                            assigned=r[rank],source_class=labels[k]['class'],represented=('unknown' if not labels[k]['class'] else int(labels[k]['class'] in ref))))
        if ctrl:models+=scores(panel,ctrl)
    if 'diverse' in panels:
        enriched=unique(E/'order_labels.tsv')
        require(all(x['order'] for x in enriched.values()) and
                not ({x['sha256'] for x in enriched.values()} & {x['sha256'] for x in natural.values()}) and
                not ({int(k[1:]) for k in natural}&{int(k[1:]) for k in enriched}),'Overlap or missing order')
        for p in ('intact','minus'):
            ref=references(p)
            field,_=calls(p,enriched,{})
            for n,keys in subsets(enriched,ref):
                channel,*stats=compare_group(p,n,keys,enriched,field)
                score['challenge_channels'].append(channel)
                score['challenge_ranks'].extend(stats)
    if models:
        score['expression_by_group']=models
        score['expression']=summarize(models)
    with staging(out) as tmp:
        for k,rows in score.items():write(tmp/(k+'.tsv'),rows)
if __name__=='__main__':evaluate(Path(sys.argv[1]))
