"""Store competition by molecule and panel for independent rank review."""
import argparse
from itertools import zip_longest
from pathlib import Path
import lineage_de as de
from lineage_de import require,digest
FIELDS=['id','base_aa','new_aa','base_nt','new_nt','base_score','new_score','aa_length','aa_coverage','aa_identity','aa_evalue','protein_call','new_nt_coverage','new_nt_length']
def extract(classification,assignments,taxonomy,out,groups=de.DEFAULT_GROUPS):
    m=de.load(assignments/'run.json')
    original=classification/'profile/origin.json'
    require(m['profile']==digest(original) and m['source']==digest(Path(de.__file__)),'Wrong rank or profile')
    require(m['taxonomy']=={k:digest(p) for k,p in [('nodes',taxonomy/'nodes.dmp'),('merged',taxonomy/'merged.dmp'),('groups',groups)]},'Changed taxonomy')
    tree=de.Tree(taxonomy,groups)
    refs=[]
    records=[]
    sources=[]
    for name in ['base','broad']:
        path=classification/name
        h,meta=de.transfer.verified(path)
        require(h==de.load(original)['inputs'][name] and meta['input_sha256']['fasta']==m['fasta'],'Wrong input')
        sources.append(meta)
        nt=path/'nucleotide'
        check=de.nucleotide.verified(nt,m['fasta'],meta['input_sha256']['nucleotide'])
        require(check==meta['nt_search'],'Nucleotide run')
        refs.append(de.confidence.references(nt,tree,check['sequences'])[0])
        records.append(de.nucleotide.records(nt))
    de.transfer.check_pair(*sources)
    def rows():
        for r,pair,first,second in zip_longest(de.table(assignments/'assignments.tsv'),de.transfer.paired(classification/'base',classification/'broad'),*records):
            require(r and pair and first and second,'Incomplete evidence')
            k=r['id']
            a,b=pair
            aa=[v['info:taxids'] for v in pair]
            nt=[]
            for record,(key,n,raw),db in zip(pair,(first,second),refs):
                require(k==key==record['transcript_id'] and len(raw)==int(record['info:nt_hits'] or 0),'Unmatched row')
                nt.append(';'.join(map(str,sorted(de.competitors(raw,db)))))
            require(set(t for v in aa+nt for t in v.split(';') if t)==set(filter(None,r['competitors'].split(';'))),'Competitors changed')
            yield [k,*aa,*nt,a['info:bitscore'],*[b['info:'+t] for t in ['bitscore','aligned_aa','query_coverage','pident','evalue','protein_call','nt_coverage','nt_aligned']]]
    with de.staging(out) as temp:
        list(de.labels(assignments,'class','exploratory',None))
        de.write_tsv(temp/'evidence.tsv',FIELDS,rows())
        de.save(temp/'run.json',dict(parent=digest(assignments/'run.json'),source=digest(Path(__file__)),output=digest(temp/'evidence.tsv')))
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ['classification','assignments','taxonomy','out']:parser.add_argument('--'+k,type=Path,required=True)
    parser.add_argument('--groups',type=Path,default=de.DEFAULT_GROUPS)
    extract(**vars(parser.parse_args()))
