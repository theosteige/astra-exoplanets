"""Inject the nominal SFF loss at the disputed time into the same K2 SAP samples."""
import sys
import pandas as pd
from imaged_roll import *


def run(digest):
    authorize(digest)
    raw,_=load()
    q=template(raw['TIME'],TRIAL,POINT,SPAN,CAD)
    # Keep empty and flagged samples unmodified.
    q=np.where((raw['SAP_QUALITY']==0)&np.isfinite(q),q,0.)
    assert np.sum(q>0.)==9
    output=[]
    for span,step in ((2.,.045),(3.5,.031),(6.,.022)):
        orig=transfer(raw,span,step)
        for sign in (1,-1):
            v=transfer({**raw,'SAP_FLUX':raw['SAP_FLUX']*(1.-sign*.004505*q)},span,step)
            assert np.array_equal(orig.n_eff.to_numpy(),v.n_eff.to_numpy(),equal_nan=True)
            keep=v.sap_resid.notna()
            def test(o):return signed_check(o.t.to_numpy()[keep],o.sap_resid.to_numpy()[keep],POINT,SPAN)
            a=test(orig);b=test(v)
            output.append(dict(span=span,step=step,sign=sign,nominal=4505.,z=b['quad_snr'],
                       original=a['quad_depth'],after=b['quad_depth'],
                       throughput=sign*(b['quad_depth']-a['quad_depth'])/4505.))
    df=pd.DataFrame(output)
    print(df.round(4).to_string(index=False))
    emit(ROOT/'recovery.csv',df)


if __name__=='__main__':run(sys.argv[1])
