"""Three reductions of one K2 observation. Exploratory ranking, no FAP claim."""
from collections import defaultdict
import json,sys,gzip
from pathlib import Path
import numpy as np
import pandas as pd
from serendip_data import authorize,source,allowed,clocks,signal,inputs,CAD,phase,FOLD,TAGS,CONTROL
from singlefold_kernel import search,shape
from sparse_event_kernel import evaluate,isolated,pairs
from precision_stress import fit,epochs
from reset_guard import event
from nearby_catalog import pin
from acquire import stamp,sha


def stats(trials):
    if not trials:return dict(n=0,z=0.,drop=0.,depth=np.nan,err=np.inf,odd=np.nan,chi=np.inf,core=0)
    area=np.array([q['info']for q in trials])
    b=area*np.array([q['depth']for q in trials])
    strong=np.argmax(b/np.sqrt(area))
    pick=np.arange(len(b))!=strong
    odd=(np.array([v['cycle']for v in trials])%2)==1
    total=b.sum()/area.sum()
    test=(b[odd].sum()/area[odd].sum()-b[~odd].sum()/area[~odd].sum())/np.sqrt(
        1./area[odd].sum()+1./area[~odd].sum())if np.any(odd)and not np.all(odd)else np.nan
    return dict(n=len(area),z=total*np.sqrt(area.sum()),depth=total,err=area.sum()**-.5,
                drop=b[pick].sum()/np.sqrt(area[pick].sum())if pick.any()else 0.,odd=test,
                chi=np.sum((b-total*area)**2/area)/max(1,len(area)-1),
                core=sum(1 for q in trials if q['depth']*np.sqrt(q['info'])>=2.))


def contrast(fc,data,r,sg,e,d,p=None):
    f=fc[0]
    out={};details=[]
    active=epochs(f[1],e,p)if p else [0]
    ts=[(j,e+j*p if p else e)for j in active]
    for source in ('FCOR','SFF','PDC','SAP','offset'):
        rows=[]
        for j,t in ts:
            if source=='offset':
                u=event(*f[1:],t,d,sg)
                if not u or u['info1']<=0:continue
                m=dict(info=u['info1'],depth=u['d1'],z=u['z1'],coverage=u['coverage'],contact=u['contact'],
                       jumps=u['jumps'],fraction=u['ratio1'],flag=u['flag'],sample_share=u['largest'])
            else:
                y=fit(*data[source][0][1:],t,d,sg,1 if source!='SAP'else 2,4.)
                if not y:continue
                m=dict(info=y['error']**-2,depth=y['depth'],z=y['z'],coverage=y['support'],resid=y['chi'],
                       sample_share=y['max_contribution'],flare=y['near_flare'])
            rows.append(dict(source=source,tc=t,cycle=j,**m))
        q=stats(rows);out.update({source+'_'+key:val for key,val in q.items()})
        details.extend(rows)
    def values(field):
        return [out[tag+'_'+field]for tag in TAGS]
    out['min_z']=min(values('z'));out['min_drop']=min(values('drop'))
    out['max_chi']=max(values('chi'));out['min_n']=min(values('n'))
    out['depth']=float(np.median(values('depth')))
    out['radius']=r.r*109.076*np.sqrt(max(0.,out['depth'])*1.e-6*(1.+getattr(r,'blend',0.)))
    out['max_odd']=max([abs(u)for u in values('odd')if np.isfinite(u)]+[0.])
    out['max_jump_share']=max([u['sample_share'] for u in details if u['source']=='offset']+[0.])
    out['score']=.50*out['min_z']+.23*out['min_drop']+.27*min(10.,out['offset_z'])
    out['score']-=.33*max(0.,out['max_odd']-2.)+.5*max(0.,np.sqrt(out['max_chi'])-1.6)
    return out,details


def evaluate_study(a,r,inject=None):
    train,fc,data=signal(a,inject)
    h,grid=search(train,r)
    y=defaultdict(list)
    index=dict(epic=r.epic,campaign=a.c,tier=r.tier)
    y['grid']=[dict(**index,**u)for u in grid]
    y['dense']=[dict(**index,**u)for u in h]
    def measure(track,sg,e,d,p,extra):
        q,detail=contrast(fc,data,r,sg,e,d,p)
        seed=dict(**index,track=track,sign=sg,epoch=e,duration=d,period=p)
        if track=='single':
            ok=(q['min_z']>=4.25 and q['offset_z']>=3.65 and extra['raw_rank']>=4.45 and
                extra['likelihood_fraction']>=.02 and q['max_jump_share']<.60)
        else:
            ratio=d*24./(r.dur_h*(p/r.prg)**(1./3.))
            q['duration_ratio']=ratio
            ok=(q['min_z']>=4.4 and q['offset_z']>=3.40 and q['min_drop']>=1.75 and
                q['max_odd']<3.35 and q['offset_drop']>1.25 and q['max_chi']<7. and
                q['max_jump_share']<.80 and q['min_n']>=2 and .32<ratio<1.45 and
                .94*r.prv<p<1.04*r.pem)
        q['screen']=bool(ok and .15<q['radius']<=2.80)
        y['tested'].append(dict(**seed,**extra,**q))
        if inject is None:y['events'].extend(dict(**seed,**row)for row in detail)
    for v in h:
        if v['rank']>8 or v['z']<4.7 or v['drop']<1.45:continue
        measure('dense',v['sign'],v['first'],v['duration'],v['period'],dict(raw_rank=v['rating'],rank=v['rank']))
    filt,starts,rows=evaluate(train,r,fc,data['SFF'])
    y['seeds']=[dict(**index,**v)for v in starts]
    y['peaks']=rows
    for row in rows:
        v=isolated(row,r,filt)
        if v:
            y['isolated'].append(v)
            extra=dict(raw_rank=v['rank'],likelihood_fraction=v['likelihood_fraction'],
                       p10=v['p10'],p50=v['p50'],p90=v['p90'])
            measure('single',v['sign'],v['tc'],v['d'],None,extra)
    for v in pairs(rows,r,filt):
        y['pairs'].append(v)
        measure('pair',v['sign'],v['a'],v['d'],v['p'],dict(raw_rank=v['rank'],cycles=v['cycles']))
    return y


def near(e,p,d,x,q):
    return abs(q/p-1.)<.0035 and abs(phase(x,p,e))<.68*d


def compare_known(a,r,science):
    train,fc,data=signal(a)
    for w in clocks().itertuples():
        if int(w.epic)!=r.epic or w.mask:continue
        e=w.epoch_bkjd;p=w.pl_orbper;d=w.duration_d
        for sg in (1,-1):
            hits=[x for x in science['dense'] if x['sign']==sg and near(e,p,d,x['first'],x['period']) and abs(phase(x['last'],p,e))<.68*d]
            q,_=contrast(fc,data,r,sg,e,d,p)
            yield dict(epic=r.epic,campaign=a.c,planet=w.pl_name,p=p,epoch=e,duration=d,sign=sg,
                       rank=min((v['rank']for v in hits),default=None),**q)


def calibration(a,r):
    rng=np.random.default_rng(217310000+r.epic)
    for rad in (1.6,2.5):
        p=r.prv*(r.pem/r.prv)**rng.uniform(.015,.985)
        b=rng.uniform(0.,.93)
        d=r.dur_h*(p/r.prg)**(1./3.)*np.sqrt(1.-b*b)/24.
        e=a.fc[0][0]+p*rng.random()
        dep=1.e6*(rad/(109.076*r.r))**2/(1.+r.blend)
        centers=np.array([e+j*p for j in epochs(a.fc[0],e,p)])
        t=a.fc[0];h=shape(phase(t,p,e),d)
        n=sum(shape(t[abs(t-u)<d+CAD]-u,d).sum()*CAD/d>=.50 for u in centers)
        for sg in (1,-1):
            def add(u):return sg*dep*shape(phase(u,p,e),d)
            z=evaluate_study(a,r,add)
            same=[v for v in z['tested']if v['sign']==sg and v['screen']]
            secure=[v for v in same if v['track']!='single'and near(e,p,d,v['epoch'],v['period'])]
            one=[v for v in same if v['track']=='single'and abs(phase(v['epoch'],p,e))<.68*d]
            seeds=[v for v in z['dense'] if v['sign']==sg and near(e,p,d,v['first'],v['period'])]
            opposite=[v for v in z['tested']if v['sign']!=sg and v['screen']and v['track']!='single'and near(e,p,d,v['epoch'],v['period'])]
            yield dict(epic=r.epic,campaign=a.c,tier=r.tier,sign=sg,rad=rad,p=p,epoch=e,b=b,duration=d,
                depth=dep,possible=len(centers),covered=n,raw_snr=dep*np.sqrt(h@h)/a.inventory['sf'],
                dense_rank=min((v['rank']for v in seeds),default=None),admitted=len(secure)>0,
                single=len(one)>0,wrong=len(opposite)>0,all=len(same))


def save(tables):
    for key in ('receipts','inventory','grid','dense','seeds','peaks','pairs','isolated','tested','events','known','injections','failures'):
        t=pd.DataFrame(tables[key])
        if not len(t.columns):t=pd.DataFrame(columns=['epic'])
        b=t.to_csv(index=False,float_format='%.13g',lineterminator='\n').encode()
        if key in ('dense','events','seeds','peaks','grid'):
            pin(FOLD/(key+'.csv.gz'),gzip.compress(b,compresslevel=6,mtime=0))
        else:pin(FOLD/(key+'.csv'),b)


def run(digest,online):
    authorize(digest)
    tables=defaultdict(list)
    for e,c in source():
        r,_=allowed(e,c)
        a,records=inputs(e,c,online)
        tables['receipts']+=records
        if not a:
            tables['failures'].append(dict(epic=e,campaign=c,reason='insufficient matching rows or unavailable product'))
            print('Incomplete',e,flush=True);continue
        tables['inventory'].append(a.inventory)
        study=evaluate_study(a,r)
        for k,v in study.items():tables[k].extend(v)
        if e in CONTROL:
            tables['known'].extend(compare_known(a,r,study))
        else:
            tables['injections'].extend(calibration(a,r))
        print(stamp(),e,c,r.tier,len(study['dense']),len(study['isolated']),len(study['pairs']),
              sum(v['screen']for v in study['tested']),flush=True)
    save(tables)
    print('Outcome counts',[(k,len(v))for k,v in tables.items()],flush=True)

if __name__=='__main__':run(sys.argv[1],'--retrieve'in sys.argv)
