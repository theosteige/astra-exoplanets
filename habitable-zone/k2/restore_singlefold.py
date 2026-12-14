"""Check or reconstruct the 643 original assigned discovery pairs."""
import argparse
import json
from pathlib import Path
from acquire import sha
from singlefold_catalog import DEST
import singlefold_data as data


def main(digest,restore):
    if restore:
        # A fresh public cache can be populated from the original URLs,
        # strictly after checking every signed script and pair assignment.
        if not __debug__:raise RuntimeError('Keep Python assertions enabled')
        raw=(DEST/'split.json').read_bytes()
        if sha(raw)!=digest:raise ValueError('Wrong external digest')
        meta=json.loads(raw)
        for k,v in meta['inputs'].items():
            if sha(Path(k).read_bytes())!=v:raise ValueError('Changed file '+k)
        data.ACTIVE=digest
    else:data.authorize(digest)
    for i,(e,c) in enumerate(data.expected(),1):
        data.inputs(e,c)
        if i%100==0:print('Checked',i,flush=True)
    print('Verified',i,'C5/C6 pairs')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('digest')
    p.add_argument('--restore',action='store_true',help='Fetch missing public discovery receipts')
    a=p.parse_args();main(a.digest,a.restore)
