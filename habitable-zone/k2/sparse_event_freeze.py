"""Seal the one- and two-event supplemental search against the same discovery list."""
import json
from pathlib import Path
from acquire import stamp,sha
from nearby_catalog import pin
from sparse_event_search import DESIGN,PARENT,load,mock
from precision_freeze import dependencies


def main():
    tests=mock()
    pin(DESIGN/'mock.json',(json.dumps(tests,indent=2)+'\n').encode())
    files=dependencies([Path('sparse_event_'+key+'.py')for key in ('kernel','search','freeze')])
    files.update([Path('design/singlefold/split.json'),Path('coherent.cpp'),DESIGN/'PROTOCOL.md',
                  DESIGN/'mock.json',Path('findings/singlefold/controls.csv')])
    f=DESIGN/'lock.json'
    time=json.loads(f.read_bytes())['utc']if f.is_file()else stamp()
    spec=dict(utc=time,parent=PARENT,files={str(p):sha(p.read_bytes())for p in sorted(files)},
        restriction='Same 643 assigned C5 or C6 discovery products only. All other data closed.')
    pin(f,(json.dumps(spec,indent=2)+'\n').encode())
    s=sha(f.read_bytes())
    print('Checked',len(load(s)),'pairs in',len(files),'inputs plus parent. SHA-256',s)


if __name__=='__main__':main()
