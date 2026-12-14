"""Adapter for missing synthetic audit attribute. The actual discovery data path provides audit."""
from pathlib import Path
import json,sys
import twovisit_independent as run
from acquire import sha,stamp
from twovisit_headers import keep,blob
from twovisit_history import R
LOCK='5c576b720585f76136cc061384c73bb65d3a939939c9da149cc8e53eeb2f5d4a'
AMEND=R/'synthetic_adapter.json'
orig=run.mock
def adapted(case,sg,seed):
    r,a,q=orig(case,sg,seed)
    for stream in a.values():
        assert not hasattr(stream,'audit')
        stream.audit={}
    return r,a,q
def verify():
    b=(R/'synthetic_lock.json').read_bytes()
    assert sha(b)==LOCK
    for n,h in json.loads(b)['digests'].items():assert sha(Path(n).read_bytes())==h
    z=json.loads(AMEND.read_bytes())
    assert z['wrapper']==sha(Path(__file__).read_bytes())and z['original']==LOCK
def main():
    if '--seal'in sys.argv:
        assert not (R/'independent.csv').exists()
        keep(AMEND,blob(dict(utc=stamp(),original=LOCK,wrapper=sha(Path(__file__).read_bytes()),
           reason='First invocation failed during construction of the very first artificial block. The shifted namespace expects the status bookkeeping attribute audit. Populate this unused attribute with an empty dictionary. No statistic had been calculated. No changes to seeds or logic.',
           error="AttributeError: 'types.SimpleNamespace' object has no attribute 'audit'")))
        print(sha(AMEND.read_bytes()))
    verify()
    if '--run'in sys.argv:
        run.mock=adapted
        run.main(True)
if __name__=='__main__':main()
