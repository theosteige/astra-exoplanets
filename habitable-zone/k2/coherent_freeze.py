"""Write or verify the K2-only search lock without opening any observations."""
from pathlib import Path
import json
import pandas as pd
from acquire import D,sha,stamp,LOCK
from coherent_catalog import DEST,write,pin
from coherent_plan import select
from coherent_kernel import synthetic
from precision_freeze import dependencies


def freeze():
    select()
    f=DEST/'split.json'
    if not f.exists():
        tests=synthetic()
        assert len(tests)==8 and all(int(v['rank'])==1 for v in tests)
        write('synthetic.csv',pd.DataFrame(tests))
    code=[Path('coherent_'+name+'.py')for name in ('catalog','plan','kernel','data','search','freeze')]
    files=dependencies(code)
    files.update([Path('coherent.cpp'),Path('sequence_k2.cpp')])
    for stage in ['everest','everest2','optics']:
        files.update(D/stage/item for item in ['sample.csv','split.json','receipts.csv'])
    files.update(D/'optics'/s for s in ('excluded.csv','imaging.csv','source.json'))
    files.update(D/s for s in ['split.json','sample.csv','inputs.csv','history.csv','stellar.csv',
                             'stellar_context.json','everest2/exclusions.csv'])
    files.update(DEST/s for s in ['potential.csv','checks.csv','sources.json','sample.csv','audit.csv',
                                   'products.csv','c16_inventory.csv','controls.csv','PROTOCOL.md','synthetic.csv'])
    utc=json.loads(f.read_bytes())['utc']if f.exists()else stamp()
    spec=dict(utc=utc,parent=LOCK,science=300,positive=2,permitted=[5,18],reserved=[16],
              survey='Offline reanalysis of earlier discovery-only EVEREST FCOR and K2SFF pairs',
              inputs={str(p):sha(p.read_bytes())for p in sorted(files)})
    pin(f,(json.dumps(spec,indent=2)+'\n').encode())
    print('Sealed',len(files),'files',sha(f.read_bytes()),flush=True)


if __name__=='__main__':freeze()
