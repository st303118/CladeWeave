"""Check how much the paired comparison changes after removing each source species."""
from collections import Counter
import csv
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from envrna import write_tsv


def drop_one(path):
    with (path/'predictions.tsv').open() as f:
        data=list(csv.DictReader(f,delimiter='\t'))
    names={r['taxid']:r['species'] for r in csv.DictReader((path/'species.tsv').read_text().splitlines(),delimiter='\t')}
    shifts=[]
    for sample in ('coding','short'):
        standard={'balanced','rare','absent'} if sample=='coding' else {sample}
        subset=[r for r in data if r['sample'] in standard]
        for tid in sorted({r['taxid'] for r in subset}):
            scores=[]
            for method in ('previous','paired'):
                rows=[r for r in subset if r['taxid']!=tid]
                called=sum(r[method]!='unresolved' for r in rows)
                good=sum(r[method]==r['origin'] for r in rows)
                scores.append((100*good/len(rows),100*good/called))
            shifts.append([sample,tid,names[tid],len(rows),
                           round(scores[1][0]-scores[0][0],4),round(scores[1][1]-scores[0][1],4)])
    return shifts


if __name__=='__main__':
    path=Path(sys.argv[1])
    shifts=drop_one(path)
    write_tsv(path/'leave_one_species_out.tsv','sample excluded_taxid excluded_species queries delta_recall_pp delta_precision_pp'.split(),shifts)
    for s in ['coding','short']:
        print(s,[(min(row[i] for row in shifts if row[0]==s),max(row[i] for row in shifts if row[0]==s)) for i in (4,5)])
