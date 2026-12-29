"""Check every labeled record against the original spliced RNA and CDS files."""
from make import read, previous, M,T
from records import *
from collections import Counter,defaultdict
from envrna import sequences
import json,statistics

def inspect(root,lengths,field,blind):
    rec=json.loads((blind/'public.json').read_text())
    for name,h in rec['files'].items():require(digest(blind/name)==h,'Changed query product '+name)
    for name,h in rec['sources'].items():require(digest(root/name)==h,'Changed source '+name)
    require(digest(lengths)==rec['length_profile']==M and digest(field)==rec['field']==T,'Profile changed')
    sizes=[len(s) for k,s in sequences(lengths)]
    possible=set(sizes)
    labels=list(read(blind/'truth.tsv'))
    queries=dict(sequences(blind/'query.fa'))
    natural=dict(sequences(field))
    require(len(queries)==len(labels)==14400 and set(queries)=={r['id'] for r in labels},'Duplicate identifier or missing label')
    aa=dict(csv.reader((blind/'mask.tsv').open(),delimiter='\t'))
    protocol=json.loads((HERE/'protocol.json').read_text())
    expected={**protocol['mix_n'],**protocol['paired'],'field':protocol['field']}
    require(Counter(r['sample'] for r in labels)==expected,'Mixture counts')
    for s,n in protocol['focal_n'].items():
        require(sum(r['sample']==s and r['group']==protocol['target'] for r in labels)==n,'Focal counts')
    selected=defaultdict(set)
    banned=previous()
    empiric=[]
    regions=Counter()
    for e in read(HERE/'sources.tsv'):
        rows=[r for r in labels if r['taxid']==e['taxid']]
        require(len(rows)==sum(int(e[col]) for col in protocol['mix_n'])+4*int(e['paired']),'Species counts')
        ids={r['rna'] for r in rows}
        acc={r['protein'] for r in rows}
        mrna={h.split()[0]:(h,s) for h,s in proteins(source(root,e,'rna')) if h.split()[0] in ids}
        cds={}
        for h,s in proteins(source(root,e,'cds')):
            a=re.search(r'\[protein_id=([^\]]+)\]',h)
            if a and a[1] in acc:cds[a[1]]=(h,s)
        for r in rows:
            hr,s=mrna[r['rna']]
            hc,c=cds[r['protein']]
            k=(r['taxid'],r['locus'])
            tag=r['sample']
            require(e['group']==r['group'] and e['assembly']==r['assembly'] and
                    locus(hr)==locus(hc)==k[1] and k not in banned and tag not in selected[k],'Source mismatch/reuse')
            selected[k].add(tag)
            i,j,x,y=map(int,[r[z] for z in ('cds_start','cds_end','start','end')])
            require(s[i:j]==c and s.find(c)==s.rfind(c) and 0<=x<y<=len(s)==int(r['transcript_length']),'CDS boundaries')
            require(s[x:y]==(queries[r['id']] if r['strand']=='+' else rc(queries[r['id']])),'Transcript origin')
            coding=max(0,min(y,j)-max(x,i))
            require(coding==int(r['coding_bases']),'Coding length')
            # Retain only complete codons inside the sampled interval, excluding the stop.
            left=max(0,(x-i+2)//3)
            right=min(len(c)//3-1,(y-i)//3)
            pep=tr(c)[left:max(left,right)]
            if len(pep)>=30:require(aa.pop(r['id'])==pep,'Peptide mask')
            if tag in protocol['mix_n']:
                require(int(r['drawn_length']) in possible and y-x==min(len(s),int(r['drawn_length'])),'Length draw')
                empiric.append(queries[r['id']])
                region=('partial' if coding<len(c) else 'intact')
                if not coding:region='UTR_only'
                elif coding<y-x:region+='_with_UTR' if coding<len(c) else '_CDS_with_UTR'
                else:region+='_CDS'
                require(region==r['region'],'Region mismatch')
                regions[region]+=1
            elif tag=='UTR':require(y-x==180 and not coding,'UTR check')
            elif tag=='junction':require(y-x==180 and coding==90,'Junction check')
            elif tag=='CDS':require((x,y)==(i,j),'CDS check')
            elif tag=='mRNA':require((x,y)==(0,len(s)) and len(s)-len(c)>=180,'Transcript check')
            else:raise ValueError(tag)
    for r in labels:
        if r['sample']=='field':
            require(r['group']=='unknown' and natural.pop(r['rna'])==queries[r['id']],'Field identity')
    require(not natural and not aa and len(selected)==7600 and all(
        v==set(protocol['paired']) or (len(v)==1 and v.issubset(protocol['mix_n'])) for v in selected.values()),'Pairing')
    print(json.dumps(dict(inputs=rec['files'],known_loci=len(selected),mixtures=len(empiric),paired_loci=600,field=5000,
        lengths_median=statistics.median(map(len,empiric)),length_profile_median=statistics.median(sizes),
        unique_oriented_mixture_sequences=len({min(s,rc(s)) for s in empiric}),regions=regions,
        previous_locus_overlap=0),indent=2))

if __name__=='__main__':inspect(*map(Path,sys.argv[1:]))
