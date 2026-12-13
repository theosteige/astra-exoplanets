"""Fixed, unmasked known-transit checks on discovery light curves. No held-out campaign is used."""
from kb_series import K, load, star, original, roster, Row
from kb_fetch import order, put, now
from deep_scan import trend
from late_kernel import dense
from kb_inventory import write
import triage
import json, math, time
PICK=['K2-415 b','K2-315 b','K2-28 b','K2-239 d','K2-264 c','K2-242 b','K2-384 b','K2-323 b','K2-286 b']
def selected():
    for e in order():
        h=star(e)
        for x in original()[e]:
            if not x.confirmed or not x.default or not 1.0<x.p<80.:continue
            if not (x.name in PICK or (h.k2_test and x.name==h.host)):continue
            hours=x.width if .35<x.width<10. else .83*h.tau*x.p**(1./3.)*24.
            depth=x.dep if 20.<x.dep<80000. else (x.rr/(109.08*h.rad))**2*1.e6
            if not 10.<depth<1.e5:continue
            yield e,h,x,Row(p=x.p,epoch=x.e,hours=max(1.10,hours),depth=depth,sign=1.)
def evaluate(e,h,x,r):
    sff,pdc,tes,raw,prov=load(e,r.p,onlyk=True)
    a=dict(epic=e,tic=h.tic,name=x.name,period=r.p,epoch_bjd_tdb=r.epoch+2457000.,hours=r.hours,depth_ppm=r.depth)
    for seq,key in [(sff,'sff'),(pdc,'pdc')]:
        fit=triage.assess(seq,r)
        d={k:fit.get(k,0.)for k in ('zc','leave','depthgp','dln_fixed','dln_minus','nvis','ntwo','zmin')}
        d['opposite_z']=triage.assess(seq,Row(p=r.p,epoch=r.epoch,hours=r.hours,depth=r.depth,sign=-1.)).get('zc',0.)
        if seq:
            q={s:trend(v,h.tau*r.p**(1./3.))for s,v in seq.items()}
            peaks=dense(q,max(.95,r.p*.6),min(90.,r.p*1.6),h.tau,max(1.65*r.depth,5000.),full=True)
            near=[y for y in peaks if abs(y['p']/r.p-1.)<.005 and abs(math.remainder(y['epoch']-r.epoch,r.p))<r.hours/24.]
            d['peak_dip']=max([y['z']for y in near if y['sign']==1],default=0.)
            d['peak_bright']=max([y['z']for y in near if y['sign']==-1],default=0.)
            tight=[y for y in near if max(abs(math.remainder(y[x]-r.epoch,r.p))for x in ['first','last'])<r.hours/24.*.30]
            d['tight_dip']=max([y['z']for y in tight if y['sign']==1],default=0.)
            d['tight_bright']=max([y['z']for y in tight if y['sign']==-1],default=0.)
        a.update({key+'_'+k:v for k,v in d.items()})
    return a
def run():
    rows=[]
    for e,h,x,r in selected():
        v=evaluate(e,h,x,r);rows.append(v)
        print(e,x.name,round(v['sff_zc'],1),round(v['pdc_zc'],1),round(v.get('sff_peak_dip',0),1),round(v.get('pdc_peak_dip',0),1),flush=True)
    write('controls.csv',rows)
if __name__=='__main__':run()
