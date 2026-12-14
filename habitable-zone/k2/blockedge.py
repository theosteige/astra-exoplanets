"""Post hoc cadence-gap diagnostic on the existing masked products and published controls."""
from blockchallenge import ROOT,OUT,SEAL,verify,allocation,authorize,retrieve_masked,partition,read,emit,CAD,mad,shape,centers
from block19_contrast import local
from block19_calibration import inject
from postchallenge import KEYS
import numpy as np
import pandas as pd


def split(blocks):
    holes=[];redacted=[]
    for t,y in blocks:
        gaps=np.diff(t)>1.5*CAD
        pre=np.r_[gaps,False];post=np.r_[False,gaps]
        keep=~(pre|post)
        holes.append((pre,post))
        redacted.append((t[keep],y[keep]))
    return holes,redacted


def probe(v,blocks,labels):
    d=v['duration'];p=v['period'];e=v['epoch'];sg=v['sign']
    holes,cut=split(blocks)
    original,rows=local(v,blocks,1,3.75,labels)
    clean,_=local(v,cut,1,3.75,labels)
    by_arm={'L':0,'R':1};details=[]
    for a in rows:
        if not a['used']:continue
        arm=by_arm[a['arm']];pre,post=holes[arm]
        t,y=blocks[arm];x=t-a['center'];h=shape(x,d);core=h>.08
        total=(h@h)
        info=lambda mask:np.sum(h[mask]**2)/total
        radius=max(5.0*d,.32)
        baseline=(abs(x)<radius)&(abs(x)>d+.5*CAD)
        dx=np.diff(t);sd=max(8.,mad(np.diff(y)[dx<1.5*CAD])*2**-.5)
        # Record extreme same and opposite excursions near the center, without
        # classifying them as independent evidence.
        beta=np.polyfit(x[baseline]/radius,y[baseline],1)
        z=-sg*(y-np.polyval(beta,x/radius))/sd
        win=abs(x)<max(2.*d,.16)
        prior=core&pre;after=core&post
        details.append(dict(**labels,arm=a['arm'],cycle=a['cycle'],center=a['center'],first_core=t[core][0],
            last_core=t[core][-1],n_core=core.sum(),before=int(prior.sum()),after=int(after.sum()),
            hit_pre=prior.any(),hit_post=after.any(),hit=(prior|after).any(),terminal=pre[core][-1],
            initial=post[core][0],lost_area=info(pre|post),peak_same=z[core].max(),peak_opp=(-z[win]).max(),
            max_leverage=np.max(h*h)/total,raw_local=a['z'],core_min=min(z[core]),core_max=max(z[core])))
    def fraction(k):
        return np.mean([q[k]for q in details])if details else np.nan
    def peak(k):
        return max([q[k]for q in details]or [np.nan])
    rec=dict(**labels,period=p,epoch=e,duration=d,full_n=original['n'],full_z=original['z'],full_drop=original['drop'],
             cut_n=clean['n'],cut_z=clean['z'],cut_drop=clean['drop'],cut_core=clean['core'],
             touched=fraction('hit'),terminal=fraction('terminal'),initial=fraction('initial'),
             max_peak=peak('peak_same'),max_opp=peak('peak_opp'),lost_area=fraction('lost_area'),
             max_leverage=peak('max_leverage'))
    return rec,details


def run():
    authorize(SEAL);verify()
    df=read(ROOT/'decisions.csv.gz')
    controls=read(OUT/'known.csv')
    syn=read(OUT/'injection.csv')
    assert len(df)==622 and len(controls)==48 and len(syn)==44
    detail=[];stat=[]
    def add(key,value,blocks):
        outcome,events=probe(value,blocks,key)
        detail.extend(events);stat.append(outcome)
    for e in allocation():
        records=df[df.epic==str(e)]
        true=controls[(controls.epic==str(e))&(controls.sign==1)]
        addins=syn[syn.epic==str(e)]
        if len(records)+len(true)+len(addins)==0:continue
        _,arms=partition(retrieve_masked(e),allocation()[e])
        for v in records.to_dict('records'):
            l={k:v[k]for k in KEYS}
            add(dict(**l,source='searched',inspect=v['inspect'],name=''),v,arms)
        for name,table in [('published',true),('injected',addins)]:
            for c in table.to_dict('records'):
                v=dict(period=c['p'],duration=c['d'],epoch=c['e'],sign=c['sign'])
                info=dict(epic=str(e),sign=c['sign'],mode='fixed',rank=0,source=name,inspect=c['recovered'],
                          name=c.get('name','injection'))
                add(info,v,arms if name=='published'else inject(arms,c,c['sign']))
    a=pd.DataFrame(stat);d=pd.DataFrame(detail)
    a['survive']=(a.cut_n>=2)&(a.cut_z>=5.1)&(a.cut_drop>=2.75)&(a.cut_core>=2.8)
    g=a.groupby(['source','sign','inspect']).agg(clocks=('epic','size'),stars=('epic','nunique'),
        median_lost=('lost_area','median'),median_cut=('cut_z','median'),remain=('survive','sum')).reset_index()
    h=d.groupby(['source','sign','inspect']).agg(events=('epic','size'),touch=('hit','sum'),pre=('hit_pre','sum'),
        post=('hit_post','sum'),terminal=('terminal','sum'),initial=('initial','sum')).reset_index()
    report=g.merge(h,on=['source','sign','inspect'],validate='one_to_one',how='left')
    emit(ROOT/'edge.csv.gz',a);emit(ROOT/'edge_events.csv.gz',d);emit(ROOT/'edge_counts.csv',report)
    print(report.round(3).to_string(index=False))
    print(a[(a.source=='searched')&(a.sign==1)&a.inspect][
        'epic mode rank period full_z cut_n cut_z cut_drop touched terminal initial max_opp lost_area survive'.split()].round(4).to_string(index=False))


if __name__=='__main__':run()
