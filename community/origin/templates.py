"""Select a blinded subset, plus natural competing transcripts from the second diatom."""
from inputs_public import *
from envrna import sequences,write_tsv
from search import staging
from collections import Counter
import subprocess, tempfile, json

def build(root,blind,out):
    m=json.loads((blind/'public.json').read_text())
    for name in ['query.fa','truth.tsv']:require(digest(blind/name)==m['files'][name],'Template binding')
    source_rows=list(read(blind/'truth.tsv'))
    seq=dict(sequences(blind/'query.fa'))
    expr={r['id']:r['taxid'] for r in source_rows if r['sample']=='expression'}
    used_loci={r['locus'] for r in source_rows if r['taxid']=='267566'}
    used_seq=set(seq.values())
    require(len(expr)==1200 and Counter(expr.values())['2843']==360,'Expression subset')
    other=next(r for r in read(HERE/'sources.tsv') if r['taxid']=='267566')
    rivals={k:s for k,(_,acc,s,_,_) in view(root,other).items()
            if k not in used_loci and 700<=len(s)<=3000 and s not in used_seq and rc(s) not in used_seq}
    with staging(out) as d,tempfile.TemporaryDirectory() as tmp:
        def write(path,items):
            with path.open('w') as f:
                for k,s in items:f.write('>'+k+'\n'+s+'\n')
        tmp=Path(tmp)
        write(tmp/'host.fa',[(k,seq[k]) for k,t in expr.items() if t=='2843'])
        write(tmp/'rival.fa',sorted(rivals.items()))
        args=['minimap2','-c','-k','13','-w','6','-t','2',str(tmp/'rival.fa'),str(tmp/'host.fa')]
        paf=subprocess.check_output(args,text=True)
        candidates=[]
        for line in paf.splitlines():
            q,l,x,y,st,k,sl,a,b,n,span,qual=line.split('\t')[:12]
            if st=='+' and int(y)-int(x)>=0.65*int(l) and int(n)>=.75*int(span):
                candidates.append((int(n)/int(span),int(n),q,k))
        pairs=[]
        for pid,n,q,k in sorted(candidates,reverse=True):
            if any(q==a or k==b for a,b,_,_ in pairs) or rivals[k] in used_seq:continue
            pairs.append((q,k,pid,n))
            used_seq.add(rivals[k])
            if len(pairs)==120:break
        require(len(pairs)>=30,'Insufficient competing RNA')
        print('Pairs',len(pairs),'Identity',pairs[0][2],pairs[-1][2])
        write_tsv(d/'pairs.tsv',['host','competitor','identity','matches'],pairs)
        write(d/'initial.fa',[(k,seq[k]) for k in expr])
        write(d/'complete.fa',[(k,seq[k]) for k in expr]+[(k,rivals[k]) for _,k,_,_ in pairs])
        write_tsv(d/'ids.tsv',['id','taxid'],list(expr.items())+[(k,'267566') for _,k,_,_ in pairs])
if __name__=='__main__':build(*map(Path,sys.argv[1:]))
