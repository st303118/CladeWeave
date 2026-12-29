"""Run the public CLI in three modes on a small constructed positive control."""
from data import *
import subprocess
def test(inputs,blind,d):
    d.mkdir()
    labels=list(read(HERE7.parents[1]/'lineages.tsv'))
    (d/'nodes.dmp').write_text('1|1|root|\n'+''.join(r['taxid']+'|1|clade|\n' for r in labels)+
                                '267566|33634|species|\n2843|33634|species|\n130081|2763|species|\n')
    (d/'merged.dmp').write_text('')
    table={e['species']:e for e in read(HERE7/'sources.tsv') if e['role']=='anchor'}
    selected={t:list(coding(inputs,table[t]))[:65] for t in ('267566','2843','130081')}
    for arm,taxa in [('base',['267566','130081']),('broad',['267566','130081','2843'])]:
        with (d/(arm+'.faa')).open('w') as aa,(d/(arm+'.fna')).open('w') as nt:
            for t in taxa:
                for i,(k,name,acc,s,pep) in enumerate(selected[t]):
                    aa.write('>'+('ref' if '_' in acc else 'gb')+'|'+acc+'|'+t+' translated CDS OS='+table[t]['organism']+'\n'+pep+'\n')
                    nt.write('>'+name+' taxid='+t+'\n'+s+'\n')
    with (d/'anchors.fa').open('w') as a,(d/'seq.fa').open('w') as f:
        for i,(key,s) in enumerate(sequences(blind/'query.fa')):
            if i>=25:break
            f.write('>'+key+'\n'+s+'\n')
        for t in ['267566','2843']:
            for i,(k,name,acc,s,pep) in enumerate(selected[t]):
                a.write('>'+name+' taxid='+t+'\n'+s+'\n')
                if i%10==0:f.write('>control'+t+'_'+str(i)+'\n'+s+'\n')
    write_tsv(d/'species.tsv','taxid genus lineage biosample assembly'.split(),
              [[table[t][k] for k in ('species','genus','lineage','sample','assembly')] for t in ['267566','2843']])
    summaries=[]
    for mode in ['both','exploratory','focal']:
        out=d/mode
        cmd=[sys.executable,'-B',HERE7.parents[1]/'classify.py','--panels',d,'--taxonomy',d,'--fasta',d/'seq.fa',
             '--mode',mode,'--anchor-reference',d/'anchors.fa','--species',d/'species.tsv','--out',out,'--threads','3']
        if mode!='exploratory':cmd+=['--target','stramenopiles']
        with (d/(mode+'.log')).open('w') as stream:subprocess.run(cmd,stdout=stream,check=True)
        summaries.append(digest(out/'summary/transcripts.tsv'))
    reuse=[sys.executable,'-B',HERE7.parents[1]/'classify.py','--profile',out/'profile','--fasta',d/'seq.fa',
           '--saved-anchors',out/'anchors','--anchor-reference',d/'anchors.fa','--species',d/'species.tsv','--out',d/'cached']
    subprocess.run(reuse,stdout=subprocess.DEVNULL,check=True)
    summaries.append(digest(d/'cached/transcripts.tsv'))
    require(len(set(summaries))==1,'Modes disagree')
    rows=list(read(out/'summary/transcripts.tsv'))
    controls=[r for r in rows if r['transcript_id'].startswith('control') and r['species_candidate_taxid']]
    require(len(rows)==39 and controls and all(r['transcript_id'].startswith('control'+r['species_candidate_taxid']+'_') for r in controls),'Control failed')
    print(len(rows),'identical rows per mode,',len(controls),'positive controls passed')
if __name__=='__main__':test(*map(Path,sys.argv[1:]))
