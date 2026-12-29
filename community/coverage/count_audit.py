"""Check the selected files and samples against the public series metadata."""
from cohort import *
def check(inputs,out):
    soft=gzip.open(inputs/'geo.soft.gz','rt').read()
    gsm={}
    for section in soft.split('^SAMPLE = ')[1:]:
        name=next(v.split(' = ')[1] for v in section.splitlines() if v.startswith('!Sample_title'))
        require(name not in gsm,'Duplicate sample')
        gsm[name]=section.splitlines()[0]
    for fn in list(TABLES.values())+['GSE145030_RSEM.isoform.NormCounts.Coral.matrix.gz','GSE145030_express_Symbiontgenes_TMM.EXP.matrix.gz']:
        require('/'+fn in soft,'Missing GEO file')
    rows=[]
    for kind,name in TABLES.items():
        path=inputs/name
        require(digest(path)==de.load(HERE/'downloads.json')[name]['sha256'],'Wrong matrix')
        with gzip.open(path,'rt') as f:
            rd=csv.reader(f,delimiter='\t')
            cols=next(rd)
            ix=[cols.index(k) for k in SAMPLES]
            total=[0.]*6
            frac=0
            n=0
            for row in rd:
                values=[float(row[j]) for j in ix]
                n+=1
                frac+=any(v%1!=0 for v in values)
                total=[a+b for a,b in zip(total,values)]
        for i,key in enumerate(SAMPLES):
            require(gsm[key]=='GSM'+str(4304591+i),'Wrong GEO ID')
            rows.append([kind,gsm[key],key,n,frac,f'{total[i]:.2f}'])
    write_tsv(out,['source','GSM','sample','transcripts','fractional_rows_across_six','count_sum_before_filter'],rows)
if __name__=='__main__':check(*map(Path,sys.argv[1:]))
