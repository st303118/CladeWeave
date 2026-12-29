"""Add a defined UniProt subset to an unmasked panel. Verify accessions before indexing."""
from pathlib import Path
import json,sys
from panels import PLAN
from search import require,staging,proteins,parse_header,digest
import shutil

def main(base,addition,out):
    meta=json.loads((base/'panel.json').read_text())
    require(meta['aa']==digest(base/'panel.faa') and meta['nt']==digest(base/'panel.fna'),
            'Base reference changed')
    seen=set()
    with staging(out) as stage:
        with (stage/'panel.faa').open('w') as f:
            for ref in (base/'panel.faa',addition):
                for header,s in proteins(ref):
                    acc=parse_header(header)[0]
                    require(acc not in seen,'Repeated accession '+acc)
                    seen.add(acc)
                    f.write('>'+header+'\n'+s+'\n')
        shutil.copyfile(base/'panel.fna',stage/'panel.fna')
        meta.update(extension=digest(addition),original_proteins=meta['proteins'],proteins=len(seen),
                    original_aa=meta['aa'],aa=digest(stage/'panel.faa'))
        (stage/'panel.json').write_text(json.dumps(meta,indent=2))
        print('Total reference proteins:',len(seen))
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
