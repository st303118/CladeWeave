"""Artificial paired reads for an end-to-end installation check. No biological sequences."""
import itertools
import random
import sys
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(ROOT))
from envrna import write_tsv

AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODE = {''.join(k):v for k,v in zip(itertools.product('TCAG',repeat=3),AA) if v!='*'}
TAXA = [(9000001,9000011,33090),(9000002,9000012,33634)]


def reverse(s):
    return s.translate(str.maketrans('ACGT','TGCA'))[::-1]


def build(out):
    rng = random.Random(87891)
    out.mkdir()
    nodes = [(1,1,'no rank')]
    with (ROOT/'lineages.tsv').open() as f:
        nodes.extend((int(r['taxid']),1,'clade') for r in csv.DictReader(f,delimiter='\t'))
    dna,protein,truth = [],[],[]
    templates = []
    for i,(species,group,clade) in enumerate(TAXA):
        nodes.extend([(group,clade,'class'),(species,group,'species')])
        for j in range(40):
            name = 'syn%d_%02d'%(i,j)
            codons = ['ATG']+[rng.choice(tuple(CODE)) for _ in range(220+j)]
            seq = ''.join(codons)+'TAA'
            if j < 38:
                dna.append('>'+name+' taxid='+str(species)+'\n'+seq+'\n')
                protein.append('>gb|TST%d%04d.1|%d artificial control OS=artificial %d\n%s\n'%(
                    i+1,j,species,i,''.join(CODE[c] for c in codons)))
            if j<36 or j>=38:
                effect = 2 if j<3 else (-2 if j<6 else 0)
                templates.append((name,seq,effect))
                truth.append((name,group,effect,int(j<36),seq))
    (out/'nodes.dmp').write_text(''.join('%d|%d|%s|\n'%v for v in nodes))
    (out/'merged.dmp').write_text('')
    for arm in ('base','broad'):
        for extension,data in (('faa',protein),('fna',dna)):
            subset = data if arm=='broad' else [r for i,r in enumerate(data) if i%38<36]
            (out/(arm+'.'+extension)).write_text(''.join(subset))
    write_tsv(out/'truth.tsv',['source','class','effect','reference','sequence'],truth)
    rows = []
    for i in range(6):
        sample = 'run%d'%i
        paths = [sample+'_'+m+'.fq' for m in '12']
        rows.append([sample,'base' if i<3 else 'shift','unit%d'%i,*paths])
        pairs = []
        for j,(name,s,effect) in enumerate(templates):
            amount = 98+3*(j%30)
            if (i>=3 and effect==2) or (i<3 and effect==-2):
                amount *= 4
            for _ in range(round(amount*rng.uniform(.80,1.20))):
                size = rng.randint(215,360)
                start = rng.randint(0,len(s)-size)
                pairs.append((reverse(s[start+size-100:start+size]),s[start:start+100]))
        rng.shuffle(pairs)
        for m,path in enumerate(paths):
            with (out/path).open('x') as f:
                for k,pair in enumerate(pairs):
                    f.write('@%s_%d/%d\n%s\n+\n%s\n'%(sample,k,m+1,pair[m],'I'*100))
    write_tsv(out/'samples.tsv',['sample','condition','unit','R1','R2'],rows)


if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('Usage: fixture.py fresh_directory')
    build(Path(sys.argv[1]))
