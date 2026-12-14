"""Optional reconstruction of prior discovery products on an empty local cache."""
import json,sys
import pandas as pd
from reseed_contrast import ONLY,PRIOR,old,authorize,sha,sample,paths,retrieve,FOLD


def restore(seal,online=False):
    if not __debug__:raise RuntimeError('Use Python with assertions enabled')
    stars=authorize(seal,online=online)
    old.authorize(PRIOR,local=not online)
    receipt=pd.read_csv(FOLD/'contrast_receipts.csv')
    assert len(receipt)==40 and set(receipt.epic)==set(ONLY)
    assert set(receipt.campaign)=={5,18}
    for e in ONLY:
        assert e in stars and not stars[e].control and sample()[e].train==(5,18)and sample()[e].test==(16,)
        for c in (5,18):
            r=receipt[(receipt.epic==e)&(receipt.campaign==c)]
            if e==211616041:
                assert e not in old.roster()
            else:
                assert r.loc[r['mode']=='FCOR','sha256'].item()==old.expected()[e,c]['FCOR']
                old.original(e,c)
            b,k=retrieve(e,c)
            assert k['sha256']==sha(b)==r.loc[r['mode']=='K2SFF','sha256'].item()
    print('Fourteen K2SFF and twelve EVEREST digests verified for C5 and C18')


if __name__=='__main__':restore(sys.argv[1],'--restore'in sys.argv)
