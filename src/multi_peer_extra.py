"""Repeat the same controls at the shifted windows that need inspection."""
import multi_peers as mp
from multi_peers import J,A
from multi_peer_fit import basic,pixel_test,field_stats,summarize
import multi_peer_fit as fit
from pathlib import Path
import sys,pandas as pd
exdir=mp.C/'checks';exdir.mkdir(exist_ok=True)
mp.C=exdir;fit.C=exdir
captured={(J,54):[2775.99],(J,14):[1688.721,1690.356],(J,74):[3339.788],(J,81):[3533.4022]}
mp.dates=lambda t,s:captured[(t,s)]
if __name__=='__main__':
    if 'fetch'in sys.argv:
        for t,s in captured:mp.one(t,s)
    out=[];allx=[]
    for (t,s),times in captured.items():
        for tc in times:
            v=basic(t,s,tc,mp.cand(t))
            if v is None:continue
            out.extend(pixel_test(v))
            for how in ('plain','peerPos','mom3','mom+flux'):
                allx.extend(field_stats(v,how))
    x=pd.DataFrame(out)
    y=summarize(pd.DataFrame(allx))
    x.to_csv(mp.P/'alt_positions.csv',index=False)
    y.to_csv(mp.P/'alt_apertures.csv',index=False)
    print(x[(x.method=='peerPos')&(x.policy=='full')][['s','tc','dep','err','east','north','gain']].round(3).to_string(index=False))
    print(y[(y.s==54)][['how','typ','depth','z','median','median_z','ngt','n3','nminus3']].round(3).to_string(index=False))

