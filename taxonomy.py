"""Read a local NCBI tree. Return the shared taxon only for traceable subjects."""
from functools import lru_cache
from pathlib import Path
from envrna import read_text, valid_label, RESERVED
from search import require


DEFAULT_GROUPS = Path(__file__).with_name("lineages.tsv")


class Taxonomy:
    def __init__(self,nodes,merged,groups=DEFAULT_GROUPS):
        self.parent = {}
        self.alias = {}
        self.genera = set()
        with read_text(nodes) as f:
            for row in f:
                fields = row.split('|',3)
                i, p = int(fields[0]), int(fields[1])
                require(i > 0 and p > 0 and i not in self.parent,'Invalid node or duplicate taxid')
                self.parent[i] = p
                if fields[2].strip()=='genus':
                    self.genera.add(i)
        require(self.parent.get(1)==1,'Root node missing')
        if merged:
            with read_text(merged) as f:
                for row in f:
                    a,b = row.split('|',2)[:2]
                    i,j = int(a),int(b)
                    require(i not in self.alias and i not in self.parent,'Invalid merged taxid')
                    self.alias[i] = j
        self.roots = {}
        with read_text(groups) as f:
            require(f.readline().strip()=='taxid\tlabel','Expected taxid and label')
            for row in f:
                i,name = row.rstrip('\r\n').split('\t')
                i = int(i)
                require(i in self.parent and i!=1 and i not in self.roots,'Invalid or repeated root')
                require(valid_label(name) and name not in RESERVED and name not in self.roots.values(),
                        'Invalid or duplicate lineage label')
                self.roots[i]=name
        require(len(self.roots)>=2,'Supply at least two competing groups')
        for i in self.roots:
            require(len(set(self.path(i)) & self.roots.keys())==1,'Overlapping lineage roots')

    @lru_cache(maxsize=150000)
    def path(self,i):
        seen, path = set(), []
        while i != 1:
            require(i not in seen,'Taxonomy cycle')
            seen.add(i)
            if i in self.alias:
                i=self.alias[i]
            elif i in self.parent:
                path.append(i)
                i=self.parent[i]
            else:
                return ()
        return tuple(path+[1])

    @lru_cache(maxsize=150000)
    def label(self,i):
        return next((self.roots[t] for t in self.path(i) if t in self.roots),None)

    def lca(self,taxids):
        paths = [self.path(i) for i in set(taxids)]
        if not paths or not all(paths):
            return None
        return next(t for t in paths[0] if all(t in other for other in paths[1:]))
