"""Execute the first visits, forecasts, controls and signed injections."""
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
from left19_data import restricted,field, authorize,source,allowed,clocks,signal,inputs,CAD,phase,FOLD,TAGS,CONTROL,RUN
from serendip_search import evaluate_study,contrast,near,epochs,shape


def evaluate(a,r,inject=None):
    compact=(r.tier=='late_M' or r.epic==211331236)
    from left19_refine import secondary
    assert inject is None  # any synthetic signal is applied before quality screening
    data=fast.evaluate(a,r)if compact else evaluate_study(a,r)
    secondary(data,a,r)
    return data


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
    # One matched pair of signs at each size, with identical phase and duration.
    rng=np.random.default_rng(379114816+r.epic)
    for draw in range(1):
        p=r.prv*(r.pem/r.prv)**rng.uniform(.002,.998)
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
                ii,gg=restricted(a,r,add)
                z=evaluate(ii,r) if ii else defaultdict(list)
                after=0 if ii is None else sum(shape(ii.fc[0]-u,d).sum()*CAD/d>=.50 for u in centers)

                same=[v for v in z['tested']if v['sign']==sg and v['screen']]
                secure=[v for v in same if v['track']!='single'and near(e,p,d,v['epoch'],v['period'])]
                one=[v for v in same if v['track']=='single'and abs(phase(v['epoch'],p,e))<.68*d]
                geometry=any(v['sign']==sg and v.get('diagnostic',False) and near(e,p,d,v['epoch'],v['period'])for v in z['tested'])
                seeds=[v for v in z['dense'] if v['sign']==sg and near(e,p,d,v['first'],v['period'])]
                opposite=[v for v in z['tested']if v['sign']!=sg and v['screen']and v['track']!='single'and near(e,p,d,v['epoch'],v['period'])]
                yield dict(epic=r.epic,campaign=a.c,tier=r.tier,draw=draw,sign=sg,rad=rad,p=p,epoch=e,b=b,duration=d,
                    depth=dep,possible=len(centers),covered=n,after=after,gate=ii is not None,retained=gg["retained"],raw_snr=dep*np.sqrt(h@h)/a.inventory['sf'],
                    dense_rank=min((v['rank']for v in seeds),default=None),admitted=len(secure)>0,
                    coarse=any(not v['track'].startswith('refine_')for v in secure),
                    refined=any(v['track'].startswith('refine_')for v in secure),
                    single=len(one)>0,geometry=geometry,wrong=len(opposite)>0,all=len(same))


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


def control_masks(a,r):
    (t,y),_,_=signal(a)
    w=clocks();q=w[w.epic.astype(int)==r.epic].set_index('pl_name')
    assert len(q)==2
    for withheld in ('K2-117 b','K2-117 c'):
        x=q.loc[withheld];target='K2-117 c'if withheld.endswith('b')else'K2-117 b'
        v=q.loc[target]
        k=abs(phase(t,x.pl_orbper,x.epoch_bkjd))>.81*x.duration_d+CAD
        h,_=fast.search((t[k],y[k]),r)
        for z in h:
            hit=near(v.epoch_bkjd,v.pl_orbper,v.duration_d,z['first'],z['period'])and abs(phase(z['last'],v.pl_orbper,v.epoch_bkjd))<.68*v.duration_d
            yield dict(epic=r.epic,campaign=a.c,mask=withheld,target=target,discard=int((~k).sum()),clock=hit,**z)

def samefield(online,tables):
    r,(data,gate)=field(online)
    tables['filtering'].append(gate)
    if data is None:
        tables['failures'].append(dict(epic=r.epic,campaign=r.campaign,reason='two-product control filtering'))
        return
    train,fc,ss=data
    r.train=(r.campaign,);r.role='positive_control';r.prv=1.24;r.pem=20.
    h,_=fast.search(train,r)
    e,p,d=r.epoch_bkjd,r.period,r.duration
    for v in h:
        hit=near(e,p,d,v['first'],v['period'])and abs(phase(v['last'],p,e))<.68*d
        tables['field_rank'].append(dict(epic=r.epic,campaign=r.campaign,clock=hit,**v))
    from serendip_search import stats
    for sg in (1,-1):
        for label,chan in [('FCOR',fc),('SFF',ss)]:
            events=[];t,y,s=chan[0][1:4]
            for j in epochs(t,e,p):
                result=fast.one(label,t,y,s,None,None,e+j*p,d,sg)
                if result:events.append(dict(cycle=j,**result))
            tables['field_known'].append(dict(epic=r.epic,campaign=r.campaign,sign=sg,channel=label,period=p,epoch=e,**stats(events)))
    print('C12 two-product positive checked',len(h),flush=True)

def save(tables):
    for key in ('receipts','inventory','grid','dense','seeds','peaks','pairs','isolated','tested','events','known','injections','failures','envelopes','excursions','activity','filtering','control_masks','field_rank','field_known','raw_excursions'):
        t=pd.DataFrame(tables[key])
        if not len(t.columns):t=pd.DataFrame(columns=['epic'])
        b=t.to_csv(index=False,float_format='%.13g',lineterminator='\n').encode()
        if key in ('dense','events','seeds','peaks','grid','activity','excursions'):
            pin(FOLD/(key+'.csv.gz'),gzip.compress(b,compresslevel=6,mtime=0))
        else:pin(FOLD/(key+'.csv'),b)


def run(digest,online):
    authorize(digest)
    tables=defaultdict(list);complete=[]
    samefield(online,tables)

    for e,c in source():
        r,_=allowed(e,c)
        raw,records=inputs(e,c,online)
        tables['receipts']+=records
        if not raw:
            tables['failures'].append(dict(epic=e,campaign=c,reason='insufficient matching rows or unavailable product'))
            print('Incomplete',e,flush=True);continue
        a,gate=restricted(raw,r)
        tables['filtering'].append(gate)
        tables['raw_excursions'].extend(activity.excursions(raw))
        if a is None:
            tables['failures'].append(dict(epic=e,campaign=c,reason='insufficient matched data after quality gate'))
            print('Gate rejected',e,flush=True);continue
        tables['inventory'].append(a.inventory)
        study=evaluate(a,r)
        activity.evaluate(a,r,study)
        for k,v in study.items():tables[k].extend(v)
        if e in CONTROL:
            tables['known'].extend(compare_known(a,r,study))
            if e==211331236:tables['control_masks'].extend(control_masks(a,r))
        else:
            tables['envelopes'].extend(envelopes(a,r,study))
            complete.append((raw,r))
        print(stamp(),e,c,r.tier,len(study['dense']),len(study['isolated']),len(study['pairs']),
              sum(v['screen']for v in study['tested']),flush=True)
    tables['injections']=[]
    for a,r in complete:
        tables['injections'].extend(calibration(a,r))
        print(stamp(),'calibration',r.epic,flush=True)
    save(tables)
    print('Outcome counts',[(k,len(v))for k,v in tables.items()],flush=True)

if __name__=='__main__':run(sys.argv[1],'--retrieve'in sys.argv)
