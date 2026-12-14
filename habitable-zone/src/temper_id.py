"""Resolve catalogue identities via VizieR mirrors, with endpoint receipts."""
import json,sys
from pathlib import Path
import pandas as pd
import temper_prior as tp
from public_records import fetch

resolve=tp.a.lookup_kic
def mirrors(p,url):
    for host in ('vizier.cds.unistra.fr','vizier.cfa.harvard.edu','vizier.nao.ac.jp'):
        b=fetch(p,url.replace('vizier.cfa.harvard.edu',host))
        if b and b'RAJ2000' in b and b'DEJ2000' in b:return b
    return None

def safe(r):
    out=resolve(r)
    assert out.get('tic') and not out.get('error'),out
    path=tp.a.META/'ids'/f'{r.KIC}.tsv.meta'
    rec=json.loads(path.read_text())
    out.update(url=rec['url'],vizier=rec)
    assert out['sha256']==rec['sha256']
    assert 'source'in out and 'exofop.json'in out['source']
    assert str(r.KIC) in out['aliases'] or r.tm_designation.replace('2MASS J','') in out['aliases']
    return out
def run(name):
    p=tp.C/name
    assert not(p/'prospective.json').exists()
    u=pd.read_csv(p/'selection.csv')
    tp.a.fetch=mirrors
    tp.a.lookup_kic=safe
    tp.metadata(name,u)
if __name__=='__main__':run(sys.argv[1])
