"""Synthetic access and numerical tests before the study opens."""
from types import SimpleNamespace
import json
import numpy as np
from block19_kernel import mock,CAD
from block19_data import partition,EDGE
from block19_catalog import DEST,sha,pin
from acquire_ext import screen


def censor_test():
    t=2061.123456+np.arange(3625)*CAD
    skip=(t>=t[0]+28.)&(t<t[0]+47.)
    header=b'BJD - 2454833, Corrected Flux\n'
    def make(token):
        data=header+b'\n'.join(f'{a:.9f},'.encode()+(token if gap else b'1.000,')
                               for a,gap in zip(t,skip,strict=True))+b'\n'
        # Split timestamps and rows across arbitrary chunk boundaries.
        res=SimpleNamespace(iter_content=lambda chunk_size:(data[i:i+59]for i in range(0,len(data),59)))
        b,receipt=screen(res,True)
        assert sha(data)==receipt['raw_sha256'] and token not in b
        r=SimpleNamespace(epic=0,train=0,role='discovery',
                          receipt=dict(first=receipt['first'],excluded=receipt['n_excluded'],
                                       retained=receipt['n_train'],sha256=sha(b)))
        row,blocks=partition(b,r)
        assert all(len(t)>100 and np.max(np.abs(y))==0. for t,y in blocks)
        assert row['analysis_gap_d']>=19.+2*EDGE
        try:partition(data,r)
        except AssertionError:pass
        else:raise RuntimeError('Uncensored bytes were not rejected')
        return row,receipt
    row,a=make(b'UNPARSEABLE_0');other,b=make(b'UNPARSEABLE_1')
    assert row==other and a['raw_sha256']!=b['raw_sha256'] and row['excluded']==skip.sum()
    return dict(masked_sha=row['sha256'],retained=row['retained'],dropped=row['excluded'],
                shutter_gap=row['analysis_gap_d'],different_raw_digests=True,
                identical_surviving_rows=True,uncensored_rejected=True)


def run():
    row=censor_test()
    out=mock()
    for a in out:
        for k in ('fit','score'):a[k]=round(float(a[k]),8)
    doc=dict(censor=row,signed=out)
    pin(DEST/'synthetic.json',(json.dumps(doc,indent=2)+'\n').encode())
    print('Passed blanking, guard and signed mock tests.',flush=True)


if __name__=='__main__':run()
