"""Static metadata for the second, explicitly K2-only stratum."""
from tiny import P,getone,FIELDS,ONLINE
from context import one,extra
from block19_catalog import emit
import numpy as np,pandas as pd,json
def run():
    tf={'epic':str,'center':str,'Gaia':str,'tid':str}
    x=pd.read_csv(P/'accepted.csv',dtype=tf);a=pd.read_csv(P/'field.csv',dtype=tf)
    y=x[~x.group_clear & x.primary]
    assert len(y)==3 and len(a)==8 and set(y.epic)=={'212006149','212095962','211725796'}
    for r in y.itertuples():
        for tag in FIELDS:
            c=getone(tag,r);print(r.epic,tag,len(c),flush=True)
    info=extra(x)
    d=[one(r,x[x.center.eq(r.epic)])for r in x[x.primary].itertuples()]
    o=pd.DataFrame(d)
    assert len(o)==11 and o.epic.is_unique
    assert set(o.epic)==set(x[x.primary].epic)
    assert set(o[o.epic.isin(a.epic)&o.clear].epic)==set(a[a.clear].epic)
    emit(P/'field11.csv',o)
    print(o[['epic','G','ruwe','plx','matched','quality','field','mixed','EB','variable','types','nearest','clear']].round(2).to_string(index=False))
if __name__=='__main__':run()
