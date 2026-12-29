"""Exercise the two-panel CLI on small positive controls, outside the accuracy benchmark."""
from data import *
import subprocess

def test(inputs,blind,d):
    d.mkdir()
    labels=list(read(HERE8.parents[1]/'lineages.tsv'))
    (d/'nodes.dmp').write_text('1|1|root|\n'+''.join(r['taxid']+'|1|clade|\n' for r in labels)+
                              '2880|33634|species|\n43935|33634|species|\n3702|33090|species|\n')
    (d/'merged.dmp').write_text('')
    table={(e['role'],e['species']):e for e in read(HERE8/'sources.tsv')}
    subset={(tag,t):list(itertools.islice(coding(inputs,table[tag,t]),80)) for tag in ['anchor','strain'] for t in ['2880','43935','3702']}
    for arm,taxa in [('base',['2880','3702']),('broad',['2880','3702','43935'])]:
        with (d/(arm+'.faa')).open('w') as aa,(d/(arm+'.fna')).open('w') as nt:
            for t in taxa:
                for i,(k,name,acc,s,pep) in enumerate(subset['anchor',t]):
                    aa.write('>gb|'+acc+'|'+t+' translated CDS OS='+table['anchor',t]['organism']+'\n'+pep+'\n')
                    nt.write('>'+name+' taxid='+t+'\n'+s+'\n')
    with (d/'seq.fa').open('w') as f:
        for key,s in itertools.islice(sequences(blind/'query.fa'),16):f.write('>'+key+'\n'+s+'\n')
        for t in ['2880','43935']:
            for i,(k,name,acc,s,pep) in enumerate(subset['anchor',t][:10]):
                f.write('>test'+t+'_'+str(i)+'\n'+s+'\n')
    for side,tag in [('first','anchor'),('second','strain')]:
        p=d/'samples'/side
        p.mkdir(parents=True)
        with (p/'reference.fa').open('w') as a:
            for t in ['2880','43935']:
                for i,(k,name,acc,s,pep) in enumerate(subset[tag,t]):a.write('>'+name+' taxid='+t+'\n'+s+'\n')
        write_tsv(p/'species.tsv','taxid genus lineage biosample assembly strain'.split(),
                  [[table[tag,t][k] for k in 'species genus lineage sample assembly strain'.split()] for t in ['2880','43935']])
    summaries=[]
    for mode in ['both','exploratory','focal']:
        out=d/mode
        cmd=[sys.executable,'-B',HERE8.parents[1]/'classify.py','--panels',d,'--taxonomy',d,'--fasta',d/'seq.fa',
             '--mode',mode,'--strain-panels',d/'samples','--out',out,'--threads','3']
        if mode!='exploratory':cmd+=['--target','stramenopiles']
        with (d/(mode+'.log')).open('w') as stream:subprocess.run(cmd,stdout=stream,check=True)
        summaries.append(digest(out/'strains/result/strain_candidates.tsv'))
    require(len(set(summaries))==1,'Different modes')
    rows=list(read(out/'strains/result/strain_candidates.tsv'))
    controls=[r for r in rows if r['id'].startswith('test') and r['screened']]
    require(len(rows)==36 and controls and all(r['id'].startswith('test'+r['screened']+'_') for r in controls),'Smoke test')
    print(len(rows),'identical rows per mode,',len(controls),'positive controls passed')
import itertools
if __name__=='__main__':test(*map(Path,sys.argv[1:]))
