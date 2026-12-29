"""Recheck label provenance, source material and panel exclusions after preparation."""
from pathlib import Path
from collections import Counter
import json,re,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from challenge import rc,tr,EXPECTED,CLOSE
from panels import assemblies,input_file
from taxonomy import Taxonomy
from envrna import digest,sequences
from search import require,proteins,parse_header
import csv

def check(inputs,tax,root):
    tree=Taxonomy(tax/'nodes.dmp',tax/'merged.dmp')
    manifest=json.loads((root/'challenge.json').read_text())
    with (root/'truth.tsv').open() as f: truth={r['id']:r for r in csv.DictReader(f,delimiter='\t')}
    expected=11650 if manifest.get('omitted_loci',0)==6300 else 7150
    require(len({(r['taxid'],r['locus']) for r in truth.values()})==expected-4000,'Locus count')
    for name,h in manifest['output_sha256'].items():
        require(digest(root/name)==h,'Challenge changed '+name)
    queries=dict(sequences(root/'queries.fa'))
    require(queries.keys()==truth.keys() and len(truth)==expected,'Wrong truth')
    deny=set()
    protein=set()
    nt=set()
    checked=0
    for e in assemblies():
        tid=int(e['taxid'])
        if tid not in EXPECTED:continue
        records={r['accession'] for r in truth.values() if r['assembly']==e['assembly']}
        require(records,'Missing organism')
        source={}
        for h,s in proteins(input_file(inputs,e,'cds_from_genomic.fna')):
            m=re.search(r'\[protein_id=([^\]]+)\]',h)
            if m and m[1] in records:
                source[m[1]]=s
        # Exclude the full genus, except for the designated congeneric controls.
        genus,=tree.genera.intersection(tree.path(tid))
        deny.add(tid if tid in CLOSE else genus)
        for k,r in truth.items():
            if r['assembly']!=e['assembly']:continue
            s=source[r['accession']]
            x=queries[k]
            require(tid==int(r['taxid']) and (tree.label(tid) or 'outside')==EXPECTED[tid],'Taxid mismatch')
            checked+=1
            if r['sample']=='shuffled':
                partner=next(queries[p] for p,z in truth.items() if z['sample']=='short' and z['assembly']==r['assembly'] and z['locus']==r['locus'])
                require(Counter(x) in (Counter(partner),Counter(rc(partner))),'Bad shuffle')
            elif r['sample']=='short':
                require(len(x)==180 and (x in s or rc(x) in s),'Bad short fragment')
                protein.update([tr(x),tr(rc(x))])
            else:
                require(x in (s,rc(s)),'Bad coding sequence')
                protein.add(tr(s)[:-1])
            nt.update([x,rc(x)])
    require(checked==expected and deny==set(manifest['excluded']),'Taxon coverage')
    count=Counter()
    for kind,words in [('faa',protein),('fna',nt)]:
        size=60 if kind=='faa' else 180
        prefix={s[:size] for s in words}
        for h,s in proteins(root/('panel.'+kind)):
            t=parse_header(h)[1] if kind=='faa' else int(h.split('taxid=')[1])
            require(tree.path(t) and not deny.intersection(tree.path(t)),'Taxon overlap')
            require(s not in words,'Identical full reference')
            # A short test sequence must never appear verbatim inside a reference.
            require(not any(s[i:i+size] in prefix and s[i:i+size] in words for i in range(len(s)-size+1)),
                    'Test fragment in reference')
            count[kind]+=1
        require(count[kind]==manifest['counts'][kind+'_kept'],'Panel size changed')
    print(json.dumps(dict(public_queries=checked,verified_references=count,excluded_nodes=sorted(deny))))
if __name__=='__main__':check(*map(Path,sys.argv[1:]))
