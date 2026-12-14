"""Public discussion metadata for dimming leaders, without opening linked observations."""
import json
from pathlib import Path
import csv
import citizen_k2 as old
from coherent_catalog import DEST as OUT
from nearby_catalog import pin

DEST=Path('findings/coherent')


def identifiers(stars=None):
    leaders={row['epic']for row in csv.DictReader((DEST/'leaders.csv').open()) if int(row['sign'])>0}if stars is None else stars
    info={r['epic']:dict(tic=r['tid'],gaia=r['Gaia'],twomass=r['tm_name'].split('J')[-1],aliases=[])
          for r in csv.DictReader((OUT/'sample.csv').open()) if r['epic'] in leaders}
    assert set(info)==leaders
    info[old.CONTROL]=old.IDS[old.CONTROL]
    return info


def main(stars=None):
    a=identifiers(stars)
    results=[]
    for epic,row in a.items():
        terms=(epic,row['tic'],row['gaia'],row['twomass'])
        for term in terms:
            results.append(old.zoo(3757,epic,term))
        for term in (epic,'epic'+epic,'epic-'+epic):
            results.append(old.zoo(3757,epic,term,True))
        print(epic,'metadata results',sum(r.get('count',0)for r in results if r['epic']==epic),
              'failures',sum('failure'in r for r in results),flush=True)
    # Exact literal checks of cached original K2 discussion snapshots.
    forums=[]
    for board,codes in old.THREADS.items():
        for code in codes:
            url=f'https://talk.planethunters.org/boards/BPH000000{board}/discussions/DPH000{code}/'
            ref,b=old.read_metadata(url,False)
            if b is not None:
                ref['exact_bytes']={e:[s for s in (e,q['tic'],q['gaia'],q['twomass'])if s.encode() in b]for e,q in a.items()}
            forums.append(ref)
    destination=DEST/'discussions.json' if stars is None else Path('tmp/coherent_citizen_preview.json')
    record=dict(targets=a,forums=forums,project=3757,results=results)
    content=(json.dumps(record,indent=2,ensure_ascii=False)+'\n').encode()
    if destination.is_file() and destination.read_bytes()!=content:
        print('Current metadata differs, retaining published receipt.',flush=True)
        destination=Path('tmp')/('fresh_coherent_'+old.digest(content)[:12]+'.json')
    pin(destination,content)
    print(len(results),len(forums),destination,flush=True)


if __name__=='__main__':
    import sys
    main(set(sys.argv[1:])if len(sys.argv)>1 else None)
