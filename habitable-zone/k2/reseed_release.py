"""Verify discovery receipts, machine decisions and all supplementary records."""
import json
from pathlib import Path
import pandas as pd
from reseed_data import FOLD,DEST,pin,sha
from reseed_search import persist


def assert_manifest(paths,root):
    for name,d in paths.items():
        p=root/name
        assert sha(p.read_bytes())==d,p


def summarize():
    p=FOLD/'alternatives.csv.gz'
    a=pd.read_csv(p)
    key=['epic','sign','group','mode']
    assert not a.duplicated(key+['n']).any()
    ok=a.dr.between(.20,1.65)&~a.selected
    b=a[ok].sort_values(key+['delta_ln','n'],ascending=[True]*4+[False,True])
    preferred=b.groupby(key).head(4)
    hz=b[b.in_range].groupby(key).head(1)
    s=pd.concat([a[a.selected],preferred,hz]).drop_duplicates(key+['n']).sort_values(key+['n'])
    persist('alternatives_short.csv.gz',s)
    doc=dict(path=str(p),sha256=sha(p.read_bytes()),bytes=p.stat().st_size,rows=len(a),saved=len(s),
            command='python reseed_competition.py '+sha((DEST/'lock.json').read_bytes()),
            excerpt='Retain the selected candidate, highest four rival log contrasts and the highest optimistic-zone rival per signed search type, star and reduction. Rivals pass the 0.2 to 1.65 duration ratio screen. Compare the full-table digest on replay.')
    pin(FOLD/'alternative_index.json',(json.dumps(doc,indent=2)+'\n').encode())
    return doc


def release():
    m=json.loads((FOLD/'scan.json').read_bytes())
    assert m['lock']==sha((DEST/'lock.json').read_bytes())
    assert_manifest(m['files'],FOLD)
    aliases=json.loads((FOLD/'alias_design.json').read_bytes())
    assert_manifest(aliases['files'],Path('.'))
    registered=json.loads((DEST/'lock.json').read_bytes())
    assert_manifest(registered['files'],Path('.'))
    records=json.loads((FOLD/'restored.json').read_bytes())
    assert len(records)==38 and len(registered['extractions'])==38
    assert all(k['seal']==m['lock']for k in records)
    for row,known in zip(records,registered['extractions'],strict=True):
        assert (str(row['epic']),row['campaign'],row['sha256'])==(known['epic'],known['campaign'],known['sha256'])
    items=set(Path(name)for name in aliases['files'])
    items.update(FOLD/name for name in m['files'])
    items.update(FOLD/name for name in ['scan.json','alias_design.json','competition.csv','alternatives_short.csv.gz',
                  'alternative_index.json','coincident.csv.gz','quality.csv','RESULTS.md','periods.csv',
                  'contrast_receipts.csv','contrast.csv','contrast_events.csv.gz','rotation.csv','rotation_events.csv.gz',
                  'rotation_parameters.csv'])
    items.update(Path(name)for name in ['reseed_release.py','reseed_common.py','reseed_health.py',
                  'reseed_contrast.py','reseed_restore_contrast.py','reseed_rotation.py','fold_stability.py','fold_rotation.py','fold_aperture.py',
                  'joint.py','search.py','design/inputs.csv','design/coherent/split.json','design/coherent/products.csv',
                  'findings/coherent/sha256.json','findings/coherent/leaders.csv'])
    record={str(k):sha(k.read_bytes())for k in sorted(items)}
    path=FOLD/'release.json'
    pin(path,(json.dumps(record,indent=2)+'\n').encode())
    print('release SHA-256',sha(path.read_bytes()),len(record),'files',flush=True)


if __name__=='__main__':
    print(summarize(),flush=True)
    release()
