"""Execute the two allowed first visits, forecasts, controls and signed injections."""
import sys,json,gzip
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from block19_catalog import read
from nearby_catalog import pin
from acquire import sha,stamp
import triplet_fast as fast
import triplet_activity as activity
from triplet_data import authorize,source,allowed,clocks,signal,inputs,CAD,phase,FOLD,TAGS,CONTROL,RUN
from serendip_search import evaluate_study,contrast,near,epochs,shape


def evaluate(a,r,inject=None):
    compact=(r.tier=='late_M' or r.epic==211331236)
    if compact:return fast.evaluate(a,r,inject)
    return evaluate_study(a,r,inject)


def compare_known(a,r,science):
    train,fc,data=signal(a)
    scorer=fast.score if r.epic==211331236 else contrast
    for w in clocks().itertuples():
        if int(w.epic)!=r.epic or w.mask:continue
        e=w.epoch_bkjd;p=w.pl_orbper;d=w.duration_d
        for sg in (1,-1):
            hits=[x for x in science['dense'] if x['sign']==sg and near(e,p,d,x['first'],x['period']) and abs(phase(x['last'],p,e))<.68*d]
            q,_=scorer(fc,data,r,sg,e,d,p)
            yield dict(epic=r.epic,campaign=a.c,planet=w.pl_name,p=p,epoch=e,duration=d,sign=sg,
                       rank=min((v['rank']for v in hits),default=None),**q)


def calibration(a,r):
    # Compare matched clocks over all three radii and both signs. Stratify period
    # to place exactly one draw in each of five equal log-period intervals.
    rng=np.random.default_rng(371125372+r.epic)
    for draw in range(5):
        p=r.prv*(r.pem/r.prv)**((draw+rng.uniform(.05,.95))/5.)
        b=rng.uniform(0.,.93)
        d=r.dur_h*(p/r.prg)**(1./3.)*np.sqrt(1.-b*b)/24.
        e=a.fc[0][0]+p*rng.random()
        centers=np.array([e+j*p for j in epochs(a.fc[0],e,p)])
        t=a.fc[0];h=shape(phase(t,p,e),d)
        n=sum(shape(t[abs(t-u)<d+CAD]-u,d).sum()*CAD/d>=.50 for u in centers)
        for rad in (1.0,1.6,2.5):
            dep=1.e6*(rad/(109.076*r.r))**2/(1.+r.blend)
            for sg in (1,-1):
                def add(u):return sg*dep*shape(phase(u,p,e),d)
                z=evaluate(a,r,add)
                same=[v for v in z['tested']if v['sign']==sg and v['screen']]
                secure=[v for v in same if v['track']!='single'and near(e,p,d,v['epoch'],v['period'])]
                one=[v for v in same if v['track']=='single'and abs(phase(v['epoch'],p,e))<.68*d]
                seeds=[v for v in z['dense'] if v['sign']==sg and near(e,p,d,v['first'],v['period'])]
                opposite=[v for v in z['tested']if v['sign']!=sg and v['screen']and v['track']!='single'and near(e,p,d,v['epoch'],v['period'])]
                yield dict(epic=r.epic,campaign=a.c,tier=r.tier,draw=draw,sign=sg,rad=rad,p=p,epoch=e,b=b,duration=d,
                    depth=dep,possible=len(centers),covered=n,raw_snr=dep*np.sqrt(h@h)/a.inventory['sf'],
                    dense_rank=min((v['rank']for v in seeds),default=None),admitted=len(secure)>0,
                    single=len(one)>0,wrong=len(opposite)>0,all=len(same))


def envelopes(a,r,q):
    scales=read(RUN/'bracket.csv');scales=scales[scales.epic.astype(int)==r.epic]
    for u in q['tested']:
        if not u['period']:continue
        for s in scales.itertuples():
            p=u['period'];S=s.lum/((p/365.256)**(4./3.)*s.mass**(2./3.))
            yield dict(epic=r.epic,campaign=a.c,track=u['track'],sign=u['sign'],epoch=u['epoch'],
                       period=p,label=s.label,temperature=s.teff,screen=u['screen'],S=S,hz_valid=s.K13_domain,
                       opt_screen=s.prv<=p<=s.pem,cons_screen=s.prg<=p<=s.pmg,
                       radius_in_band=s.R15_MK_domain and s.R15_T_domain,radius=s.r/r.r*u['radius'])


def save(tables):
    for key in ('receipts','inventory','grid','dense','seeds','peaks','pairs','isolated','tested','events','known','injections','failures','envelopes','excursions','activity'):
        t=pd.DataFrame(tables[key])
        if not len(t.columns):t=pd.DataFrame(columns=['epic'])
        b=t.to_csv(index=False,float_format='%.13g',lineterminator='\n').encode()
        if key in ('dense','events','seeds','peaks','grid','activity','excursions'):
            pin(FOLD/(key+'.csv.gz'),gzip.compress(b,compresslevel=6,mtime=0))
        else:pin(FOLD/(key+'.csv'),b)


def run(digest,online):
    authorize(digest)
    tables=defaultdict(list);complete=[]
    for e,c in source():
        r,_=allowed(e,c)
        a,records=inputs(e,c,online)
        tables['receipts']+=records
        if not a:
            tables['failures'].append(dict(epic=e,campaign=c,reason='insufficient matching rows or unavailable product'))
            print('Incomplete',e,flush=True);continue
        tables['inventory'].append(a.inventory)
        study=evaluate(a,r)
        activity.evaluate(a,r,study)
        for k,v in study.items():tables[k].extend(v)
        if e in CONTROL:
            tables['known'].extend(compare_known(a,r,study))
        else:
            tables['envelopes'].extend(envelopes(a,r,study))
            complete.append((a,r))
        print(stamp(),e,c,r.tier,len(study['dense']),len(study['isolated']),len(study['pairs']),
              sum(v['screen']for v in study['tested']),flush=True)
    for a,r in complete:
        tables['injections'].extend(calibration(a,r))
        print(stamp(),'calibration',r.epic,flush=True)
    save(tables)
    print('Outcome counts',[(k,len(v))for k,v in tables.items()],flush=True)

if __name__=='__main__':run(sys.argv[1],'--retrieve'in sys.argv)
