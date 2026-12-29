"""Count reference classes from the actual FASTA headers, including UniProt OX fields."""
from bench import *
from search import parse_header
from collections import Counter

def coverage(panel,tax,output):
    meta=de.load(L.parent/'origin/results/panel.json')
    tree=de.Tree(tax)
    counts={}
    for name,h in meta['outputs'].items():
        p=panel/name
        require(digest(p)==h,'Reference changed')
        classes=Counter()
        with p.open() as file:
            for header in file:
                if not header.startswith('>'):continue
                t=parse_header(header[1:].rstrip('\r\n'))[1] if name.endswith('faa') else int(header.split('taxid=')[1])
                require(tree.path(t),'Taxonomy mismatch')
                classes[str(tree.ancestor(t,'class') or 'unranked')]+=1
        require(sum(classes.values())==meta['counts']['_'.join(name.split('.')[::-1])],'Reference count')
        counts[name]=classes
    de.save(output,counts)
if __name__=='__main__':coverage(*map(Path,sys.argv[1:]))
