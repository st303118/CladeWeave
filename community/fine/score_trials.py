"""Calculate operating characteristics with one BH family per simulated trial."""
from panel import *
from statistics import mean,stdev
from math import sqrt
from model_review import close
from envrna import write_tsv

def trial_rows(path,phase,n):
    m=64 if phase=='first' else 256
    data=collections.defaultdict(dict)
    for r in read(path/'truth.tsv'):
        g=int(r['group'])
        require(r['id'] not in data[g],'Repeated locus')
        data[g][r['id']]=(int(r['beta']),float(r['alpha']))
    require(set(data)==set(range(1,m+1)) and all(len(a)==600 for a in data.values()),'Wrong simulation size')
    passed=collections.defaultdict(set)
    for r in read(path/'counts.tsv'):
        if sum(int(z)>=10 for z in list(r.values())[1:])>=n:passed[int(r['id'].split('_')[0][1:])].add(r['id'])
    tests=collections.defaultdict(list)
    for r in read(path/'fit/tests.tsv'):
        require(r['method'] in ('Wald','QL') and r['contrast']=='B','Wrong model')
        tests[int(r['group']),r['method']].append(r)
    require(len(tests)==m*2,'Missing tests')
    for (g,method),block in sorted(tests.items()):
        ids=[r['id'] for r in block]
        require(len(ids)==len(set(ids)) and set(ids)==passed[g] and passed[g]<=data[g].keys(),'Different testing universe')
        sig={}
        for r,q in zip(block,de.adjust(block)):
            require(close(r['adj'],q),'Invalid correction')
            if q!='NA' and q<.05:sig[r['id']]=float(r['lfc'])
        trial=(g-1)%128+1
        scenario='shared' if g>128 else 'spread'
        null=trial<=(32 if phase=='first' else 64)
        truth=data[g]
        if phase=='repeat':
            expect={.23:600} if g>128 else {.04:200,.15:200,.5:200}
            require(collections.Counter(a for b,a in truth.values())==expect,'Dispersion mismatch')
        expected=collections.Counter(b for b,a in truth.values())
        require(expected==({0:600} if null else {0:480,-1:30,1:30,-2:30,2:30}),'Wrong truth')
        false=[k for k in sig if not truth[k][0]]
        flipped=sum(v*truth[k][0]<0 for k,v in sig.items())
        yield dict(stage=phase,n=n,dispersion=scenario,design='null' if null else 'mixed',trial=trial,method=method,
            eligible=len(block),tested=sum(r['p']!='NA' for r in block),calls=len(sig),false=len(false),
            high_dispersion_false=sum(truth[k][1]==.5 for k in false),wrong_direction=flipped,
            twofold=sum(abs(truth[k][0])==1 for k in sig),fourfold=sum(abs(truth[k][0])==2 for k in sig))

def summarize(records):
    grouped=collections.defaultdict(list)
    for r in records:grouped[tuple(r[k] for k in ('stage','n','dispersion','design','method'))].append(r)
    for key,block in sorted(grouped.items()):
        m=len(block)
        require(m==(32 if key[0]=='first' else 64) and len({r['trial'] for r in block})==m,'Trial count')
        n_any=0
        fdp=[]
        for r in block:
            hits=int(r['calls'])
            require(int(r['false'])+int(r['twofold'])+int(r['fourfold'])==hits,'Bad total')
            n_any+=int(hits>0)
            fdp.append(int(r['false'])/max(hits,1))
        def total(field):return sum(int(r[field]) for r in block)
        power=[round(total(k)/(60*m),5) if key[3]=='mixed' else 'NA' for k in ('twofold','fourfold')]
        yield [*key,m,n_any,total('calls'),total('false'),total('high_dispersion_false'),total('wrong_direction'),
            round(mean(fdp),5),round(stdev(fdp)/sqrt(m),5),*power]
HEADER='stage n dispersion design method trials any calls false high_dispersion_false wrong_direction mean_fdp mc_se power_twofold power_fourfold'.split()
if __name__=='__main__':
    root,phase,out=sys.argv[1:]
    require(phase in ('first','repeat'),'Phase')
    rows=[r for n in [3,8] for r in trial_rows(Path(root)/('n'+str(n)),phase,n)]
    write_tsv(Path(out),list(rows[0]),(r.values() for r in rows))
