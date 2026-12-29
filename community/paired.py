"""Second challenge on disjoint loci. Compare the two panels under the same tier rules."""
import argparse
import csv
from pathlib import Path
from reproduce import call
from challenge import main as challenge
from score import score
from search import require
from audit import check

def main(a):
    base=a.out
    tax=a.taxonomy
    challenge(a.inputs,a.production,tax,base,a.previous,a.extra)
    # Keep the taxonomy audit's memory footprint separate from the search.
    check(a.inputs,tax,base)
    compare(a,base,tax)

def compare(a,base,tax):
    call('nucleotide.py','--reference',base/'panel.fna','--fasta',base/'queries.fa',
         '--out',base/'nt','--threads',a.threads)
    for tag,db,protein in [('combined','db','panel.faa'),('original','original_index','legacy.faa')]:
        call('search.py','index','--proteins',base/protein,'--out',base/db,'--threads',a.threads)
        call('annotate.py','--fasta',base/'queries.fa','--db',base/db,'--nodes',tax/'nodes.dmp',
             '--merged',tax/'merged.dmp','--mode','both','--target','Rhodophyta','--out',base/tag,
             '--threads',a.threads,'--nt-matches',base/'nt','--nucleotide',base/'panel.fna')
    def loci(path):
        with (path/'truth.tsv').open() as f:
            return {(r['taxid'],r['locus']) for r in csv.DictReader(f,delimiter='\t')}
    require(not (loci(base)&loci(a.previous)),'Repeated locus')
    score(base,base/'combined',tax,base/'scores')

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    for name in ('inputs','production','previous','extra','out','taxonomy'):
        cli.add_argument('--'+name,type=Path,required=True)
    cli.add_argument('--threads',type=int,default=4)
    main(cli.parse_args())
