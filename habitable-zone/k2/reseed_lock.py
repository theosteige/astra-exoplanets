"""Survey lock for an offline C5+C18 search on earlier observations."""
import json,sys
from pathlib import Path
from acquire import D,sha,stamp
from precision_freeze import dependencies
from coherent_data import offline
from reseed_data import DEST,ledger,authorize,sources,pin,ASSIGNMENT,FOLD,ARC,read
from reseed_mock import main as simulate
from reseed_alias_mock import main as challenge


def requirements():
    todo=dependencies([Path('reseed_'+k+'.py')for k in (
        'catalog','astrometry','plan','data','kernel','mock','alias_mock','lock','search')])
    todo.update([Path('coherent.cpp'),Path('sequence_k2.cpp')])
    todo.update(D/k for k in ['sample.csv','split.json','history.csv','stellar.csv','stellar_context.json','inputs.csv',
        'pdc.json','pdc_inputs.csv','coherent/potential.csv','coherent/audit.csv','coherent/controls.csv','coherent/split.json',
        'nearby/sources.json','latek/inputs.csv','latek/split.json','return19/registration.json'])
    p=D/'latek/split.json'
    for k,h in json.loads(p.read_bytes())['files'].items():
        path=p.parent/k
        assert sha(path.read_bytes())==h
        todo.add(path)
    todo.update(Path('findings')/k for k in ['everest/trials.csv','everest2/trials.csv','coherent/trials.csv.gz',
        'coherent/leaders.csv','coherent/apertures/screen.csv','latek/trials.csv','pdc_triage/events.csv'])
    todo.update(DEST/k for k in ['PROTOCOL.md','candidates.csv.gz','checks.csv.gz','c16.csv','provenance.json',
               'static.csv','sample.csv','products.csv','earlier_times.csv','earlier_surveys.csv.gz','mock.csv','alias_mock.csv'])
    for path in (DEST/'gaia').iterdir():
        if path.name.startswith('rs_'):todo.add(path)
    assert all('archive'not in k.parts and 'tmp'not in k.parts and not k.is_absolute()for k in todo)
    return todo


def main():
    sys.addaudithook(offline)
    assert __debug__
    dest=DEST/'lock.json'
    if not dest.exists():assert not ARC.exists()
    ledger();simulate();challenge()
    files=requirements()
    x=read(DEST/'products.csv')
    assert len(x)==148 and sum(x.restore_columns)==38 and sum(x.control)==4
    assert len(read(DEST/'c16.csv'))==600
    assert len(read(DEST/'earlier_times.csv'))==111 and len(read(DEST/'earlier_surveys.csv.gz'))==3937
    when=json.loads(dest.read_bytes())['utc']if dest.exists()else stamp()
    info=dict(utc=when,assignment=ASSIGNMENT,science_stars=72,positive_stars=2,restore_count=38,
        campaigns=[5,18],forbidden='All C16, all TESS, all other exposures and time series.',
        extractions=[dict(epic=e.epic,campaign=int(e.campaign),sha256=e.sha256)for e in x[x.restore_columns].itertuples()],
        files={str(k):sha(k.read_bytes())for k in sorted(files)})
    pin(dest,(json.dumps(info,indent=2)+'\n').encode())
    digest=sha(dest.read_bytes())
    stars=authorize(digest)
    for target in stars:
        for c in (16,17,19):
            try:sources(target,c)
            except ValueError:continue
            raise ValueError('Accepted an invalid campaign')
    print('Digest',digest,'files',len(files),'roster',len(stars),flush=True)


if __name__=='__main__':
    if len(sys.argv)==2:print('Verified',len(authorize(sys.argv[1])),'discovery targets')
    else:main()
