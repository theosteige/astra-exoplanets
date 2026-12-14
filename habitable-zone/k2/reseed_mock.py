"""Closed calibration on known clocks embedded in fully simulated visits."""
from types import SimpleNamespace as NS
import sys
import numpy as np
from coherent_data import offline
from reseed_kernel import CAD,shape,phase,events,reduce,search,nested
from coherent_search import matches
from reseed_catalog import pd,save


def simulated(r,p,d,depth,seed):
    rng=np.random.default_rng(seed)
    raw={};signs={}
    for c,start,number in [(5,2306.01,3600),(18,3420.07,2420)]:
        t=start+CAD*np.arange(number)
        x=np.arange(number)%12/12.-.5
        y=rng.normal(0.,.02,number)
        base=1.e6+900.*np.sin(1.273*t)+rng.normal(0.,520.,number)
        q=np.where(x<-.48,1048576,0)
        q[rng.random(number)<.02]=262144
        raw[c]=dict(TIME=t,PDCSAP_FLUX=base+1400.*x,SAP_FLUX=base+14200.*x+3300.*x*x,
           SAP_QUALITY=q,POS_CORR1=x,POS_CORR2=y,PDCSAP_FLUX_ERR=np.full(number,510.))
        signs[c]=depth*shape(phase(t,p,2313.839),d)
    return raw,signs


def main():
    sys.addaudithook(offline)
    record=[]
    for index,(p,d,depth,rv,rg,mars,radius,mass)in enumerate([
            (12.37091,.081,1450.,9.4,13.4,38.,.232,.213),
            (26.61691,.088,1290.,17.,24.,69.,.32,.31),
            (59.03855,.161,1180.,41.,58.,170.,.523,.5),
            (93.2681,.211,1470.,81.,115.,305.,.738,.731)]):
        r=NS(tid='fake',prv=rv,prg=rg,pem=mars,r=radius,mass=mass,dur_h=1.815*radius*(rg/mass)**(1./3.),
             lum=.04,control=False)
        raw,inputs=simulated(r,p,d,depth,50572+index)
        for sg in (1,-1):
            data={c:nested(raw[c],'PDC',sg*inputs[c])for c in raw}
            hits,tiles=search(r,data)
            for h in hits:
                h['first']=h['epoch'];h['last']=h['epoch']+h['cycles']*h['period']
            found=[a for a in hits if a['sign']==sg and matches(a,p,2313.839,d)]
            exact=dict(period=p,epoch=2313.839,duration=d,sign=sg)
            full=reduce(events(data,exact))
            mirror=reduce(events(data,{**exact,'sign':-sg}))
            assert np.isclose(full['z'],-mirror['z']) and full['z']>0
            rec=dict(p=p,sign=sg,d=d,depth=depth,z=full['z'],drop=full['drop'],n=full['n'],rank=min(
                (a['rank'] for a in found),default=None),trials=len(hits),match=bool(found))
            print(rec,flush=True)
            record.append(rec)
    save('mock.csv',pd.DataFrame(record))


if __name__=='__main__':main()
