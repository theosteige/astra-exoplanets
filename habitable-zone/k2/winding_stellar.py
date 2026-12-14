"""Stellar-model sensitivity of the C12 alternatives. No observation files are accessed."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from block19_catalog import emit,sha,pin

PARENT='929504ed1d2400ea0f5a60904df31e9fa1ab27080ad33345ab4a53afbe47a065'
BASE=Path('findings/windings/245940514')
TABLE=BASE/'colors.csv'


def sensitivity():
    assert sha(TABLE.read_bytes())==PARENT
    colors=pd.read_csv(TABLE)
    post=pd.read_csv(BASE/'posterior.csv.gz')
    out=[]
    for n in range(1,5):
        q=post[post.n==n]
        period=62.88472/n
        source=colors[np.abs(colors.period-period)<1.e-4]
        assert len(q)==1024 and len(source)==12
        pert=np.random.default_rng(1916054+n).standard_normal(len(q))
        for v in source.itertuples():
            r=v.R+np.where(pert<0,v.R-v.R_16,v.R_84-v.R)*pert
            for contamination in (0.,.05,.20):
                rp=r*109.076*np.sqrt(q.depth_ppm.to_numpy()*(1.+contamination)*1.e-6)
                row=dict(n=n,period=period,case=v.case,band=v.band,dilution_ratio=contamination,
                    S=v.flux,p_optimistic=v.optimistic,p_conservative=v.conservative,
                    f_area_le_16=np.mean(rp<=1.6),f_area_le_25=np.mean(rp<=2.5))
                for k,x in zip(('R16','R50','R84'),np.quantile(rp,(.16,.5,.84))):row[k]=x
                out.append(row)
    results=pd.DataFrame(out)
    emit(BASE/'size_sensitivity.csv',results)
    show=results[results.dilution_ratio==0.]
    print(show.groupby('n')[['S','p_optimistic','p_conservative','R50','f_area_le_25']].agg(['min','max']).round(4).to_string())


if __name__=='__main__':
    if len(sys.argv)>1:
        b=Path(sys.argv[1]).read_bytes()
        assert sha(b)==PARENT
        pin(TABLE,b)
    sensitivity()
