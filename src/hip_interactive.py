"""Offline, self-contained interactive inspection of actual TESS points."""
import pandas as pd, numpy as np, json
from pathlib import Path
R=Path('results/hip8152')
F=Path('figures/hip8152')
def data():
    a=pd.read_csv(R/'figdata/lightcurve.csv')
    z=pd.read_csv(R/'figdata/passages.csv')
    m=pd.read_csv(R/'figdata/models.csv')
    result={}
    for i in [0,30,97,107,108]:
        k=m.loc[m.sec==i,'hours model lo hi'.split()]
        d=a[a.sec==i]
        result[str(i)]={'model':k.round({'hours':4,'model':1,'lo':1,'hi':1}).values.tolist()}
        if not i:continue
        s=z[z.sec==i].iloc[0]
        result[str(i)].update(date=pd.to_datetime(s.date).strftime('%-d %b %Y'),cycle=int(s.ncycle),
            depth=int(round(s.depth)),err=int(round(s.e_depth)),fraction=int(round(s.coverage*100)),
            obs=d[['hours','flux','sigma','model','alt_oot']].round({'hours':6,'flux':2,'sigma':2,'model':1,'alt_oot':2}).values.tolist())
    return result
def main():
    src=Path('src/hip_interactive.html').read_text()
    (F/'transits.html').write_text(src.replace('/*DATA*/null',json.dumps(data(),separators=(',',':'))))
if __name__=='__main__':main()
