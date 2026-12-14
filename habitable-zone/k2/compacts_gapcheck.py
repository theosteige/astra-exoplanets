"""Quantify loss from a flagged contact without changing the three-clean-event rule."""
from types import SimpleNamespace as NS
import numpy as np,pandas as pd
from deep_rehearsal import generate
from deep_diagnostics import proposed
from compacts_run import challenge,add
from compacts_status import subset
from compacts_history import emit,R
from search import CAD

def main():
    r,x,_,_,_=generate('none')
    masked=np.sin(x.t*2*np.pi/3.11)>.975
    out=[];parts=[]
    for i in range(3):
        p,e,d,rad,amp=proposed(x.t[0],r,i)
        for sg in (1,-1):
            for tag,mask in [('all',np.zeros(len(x.t),bool)),('flagged',masked)]:
                case=NS(basic=x,clean=subset(x,~mask),strict=subset(x,~mask),marked=x.t[mask],audit={})
                q=dict(period=p,epoch=e,duration=d,sign=sg)
                hit,local=challenge(add(case,p,e,d,amp*sg),q)
                out.append(dict(mode=tag,radius=rad,**q,**hit))
                parts.extend(dict(mode=tag,radius=rad,**q,**z)for z in local)
    f=pd.DataFrame(out)
    assert (f[f['mode']=='all'].shape_n==3).all()and(f[f['mode']=='flagged'].shape_n==2).all()
    print(f[['mode','radius','sign','shape_n','shape_z','shape_wing','ln_impulse','ln_pulses','profile_pass']].round(3).to_string(index=False))
    emit(R/'coincidence.csv',f);emit(R/'coincidence_parts.csv',pd.DataFrame(parts))
if __name__=='__main__':main()
