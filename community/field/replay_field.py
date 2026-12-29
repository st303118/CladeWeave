"""Fetch the pinned marine prefixes or rerun the field comparisons with supplied panels."""
import argparse,subprocess,shutil
from field_data import *
from order_challenge import collect
from panels import build
from coverage import coverage
from check_modes import check

def get(inputs):
    specs=de.load(HERE/'downloads.json')
    inputs.mkdir(parents=True,exist_ok=True)
    for stem in ('taxonomy.tsv','fna','metaT.occurrences'):
        start=0
        for key in (PLAN['occurrences'] if stem=='metaT.occurrences' else [stem]):
            target=inputs/(key+'.part')
            size,checksum=specs[target.name]
            end=start+size-1
            if not target.exists():
                temp=target.with_suffix('.incomplete')
                require(not temp.exists(),'Previous download incomplete')
                subprocess.run(['curl','--max-time','900','--max-filesize',str(size),'-fsSL',
                     '--range',str(start)+'-'+str(end),ROOT+stem+'.gz','-o',temp],check=True)
                require(temp.stat().st_size==size and digest(temp)==checksum,'Incomplete or changed data')
                temp.rename(target)
            require(target.stat().st_size==size and digest(target)==checksum,'Unexpected local data')
            start=end+1

def run(inputs,taxonomy,work,download,threads,algal,community,blind):
    if download:get(inputs)
    work.mkdir(parents=True)
    prepare_field(inputs,taxonomy,work/'field')
    collect(inputs,taxonomy,work/'enriched')
    for key,source in [('labels.tsv','field/labels.tsv'),('libraries.tsv','field/libraries.tsv'),
                        ('sample.json','field/sample.json'),('order_labels.tsv','enriched/labels.tsv'),
                        ('enriched.json','enriched/enriched.json')]:
        require(digest(work/source)==digest(HERE/'evidence'/key),'Draw changed '+key)
    if not any([algal,community,blind]):
        print('Verified both natural transcript draws.')
        return
    require(all([algal,community,blind]) and threads>=1,'All three inputs required to rerun searches')
    require(digest(blind/'query.fa')==de.load(BASE/'draw.json')['query.fa'],'Wrong controls')
    reduced=work/'reduced'
    build(algal,taxonomy,reduced)
    coverage(community,taxonomy,work/'classes.json')
    require(digest(work/'classes.json')==digest(HERE/'evidence/diverse/classes.json'),'Different reference classes')
    natural=work/'field/query.fa'
    extra=work/'enriched/query.fa'
    mixed=work/'mixed.fa'
    mixed.write_bytes(natural.read_bytes()+(blind/'query.fa').read_bytes())
    for name,q,p in [('ocean',natural,algal),('omit',mixed,reduced),('diverse',natural,community),
                     ('intact',extra,algal),('minus',extra,reduced)]:
        root=work/name
        expected=HERE/'evidence'/name
        require(digest(p/'panel.json')==digest(expected/'panel.json'),'Panel mismatch')
        subprocess.run([sys.executable,'-B',L.parents[1]/'classify.py','--panels',p,'--taxonomy',taxonomy,
            '--mode','both','--target',PLAN['field_target'],'--fasta',q,'--out',root,'--threads',str(threads)],check=True)
        de.assign(root,taxonomy,root/'ranks')
        check(q,root)
        require(digest(root/'ranks/assignments.tsv')==digest(expected/'assignments.tsv'),'Review search differences for '+name)
        print(name,'matched')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['inputs','taxonomy','work','algal','community','blind']:
        p.add_argument('--'+name,type=Path,required=name in ('inputs','taxonomy','work'))
    p.add_argument('--download',action='store_true')
    p.add_argument('--threads',type=int,default=8)
    run(**vars(p.parse_args()))
