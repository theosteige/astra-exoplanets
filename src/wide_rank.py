"""Compress the pair grid for native-reduction and catalogue review.
First choose phase-independent seeds without looking at the ancillary data.
Keep opposite signs, direct matches, and catalog/earlier-visit overlaps flagged.
"""
from pervisit import input_data,assess,BASE,getobs,SimpleNamespace
from wide_search import *
from prepare import signals,delta
import hashlib,traceback,json,gzip
from pathlib import Path
from lightcurves import cache
from concurrent.futures import ThreadPoolExecutor
RR=R/'widereview';RR.mkdir(exist_ok=True)
def trim(f):
    tic=int(f.stem)
    with np.load(f) as z:
        h=z['H'];tau=float(z['tau']);nsec=int(z['nsec'])
    if not len(h):return
    x=h[(h[:,7]>5.4)&(h[:,10]>=2)&(h[:,11]>=1)&(h[:,6]<9.)]
    a=x[(x[:,7]>6.15)&(x[:,15]>=2)&(x[:,5]>4.)&(x[:,13]>-4.)]
    tlist=[];v=[]
    for sign in [1,-1]:
        u=a[a[:,17]==sign]
        if not len(u):continue
        # remove peak copies from many pair and width hypotheses
        times=[]
        for r in u[np.argsort(-u[:,7])]:
            i,j,k,P,z,drop,chi,rank,n,n3,nsec3,clear,peak,weak,depth,n4,n5,_,hours,nmin,seeds=r
            p=P/BINS;ep=i/BINS;tb=j/BINS
            dr=hours/(24.*tau*np.cbrt(p))
            if not .34<dr<1.7 or peak>z*1.25:continue
            if any(abs(delta(ep,old,oe))<max(.048,hours/36.) and abs(delta(tb,old,oe))<max(.048,hours/36.) and (abs(p/old-1.)<.008 or (n==2 and otc==2))for old,oe,otc in times):continue
            times.append((p,ep,n))
            opp=x[(x[:,17]!=sign)&(x[:,9]>=min(n3,3)),7].max(initial=0.)
            code=hashlib.sha1(f'{tic}_{sign}_{p:.9f}_{ep:.6f}_{hours:.3f}'.encode()).hexdigest()[:10]
            tlist.append([f'{tic}_w{code}',tic,sign,p,ep,tb,hours,n,n3,nsec3,n4,n5,clear,peak,weak,drop,rank,z,chi,dr,depth*1e6,opp,nsec])
            if len(times)>=12:break
    return tlist
def compile(label='all'):
    dest=RR/f'{label}.parquet'
    have=set();seen=[]
    for f in sorted(WD.glob('*.npz')):
        v=trim(f);have.add(int(f.stem))
        if v:seen.extend(v)
    a=pd.DataFrame(seen,columns='key tic sign period epoch tend duration n n3 nsec3 n4 n5 clear peak weak drop rank z chi dr ppm opp nsec'.split())
    m=pd.read_csv(R/'search_cohorts.csv')
    x=a.merge(m[['tic','tmag','rad','mass','batch']],on='tic',how='left')
    x['local']=x['rank']
    x['batch']='long_'+x['batch'].fillna('other')
    x['rguess']=x.rad*np.sqrt(x.ppm*1.e-6)*109.
    x['known']=100.;x['near']=0;x['tce']=0;x['done']=False
    g=pd.read_csv(R/'known.csv')
    vv=pd.read_csv(R/'visits.csv')
    cat=pd.read_parquet('data/index/events.parquet',columns=['tic','period','time0bt','duration','model_snr','end']).rename(columns={'period':'pl_orbper','time0bt':'t0','duration':'pl_trandur'})
    for group,where in [(g,'near'),(cat,'tce')]:
        y=x[['key','tic','period','epoch','tend','duration']].merge(group[['tic','pl_orbper','t0','pl_trandur']],on='tic')
        p=y.pl_orbper.fillna(1.e5);e=y.t0.fillna(-1.e4)
        q1=abs(delta(y.epoch,p,e));q2=abs(delta(y.tend,p,e))
        width=np.maximum(y.duration,y.pl_trandur.fillna(2.).clip(.5,16.))/24.
        rel=abs(y.period/p-1.)
        tm=((q1<width*.85).astype(int)+(q2<width*.85).astype(int))
        agg=y.assign(rel=rel,both=(tm+4*(rel<.003))).groupby('key').agg({'rel':'min','both':'max'})
        x[where]=x.key.map(agg.both).fillna(0.).astype(int)
        if where=='near':x['known']=x.key.map(agg.rel).fillna(100.)
    b=x.merge(vv[['tic','sign','period','epoch','hours']],on=['tic','sign'],suffixes=['','_v'])
    unique=(abs(delta(b.epoch,b.period_v,b.epoch_v))<b.duration/32.)&(abs(delta(b.tend,b.period_v,b.epoch_v))<b.duration/32.)&(abs(b.period/b.period_v-1.)<.002)
    x['done']=x.key.isin(b[unique].key)
    x['score']=x['rank']+.72*(x.n3>=3)+.43*(x.n3>=4)+.13*(x.nsec3.clip(upper=7)-2)+.18*(x.n5>=2)+.15*(x.clear>=3)-.32*(x.near>0)-.50*(x.tce>=2)-1.10*(x.rguess>10.)-1.5*(x.rguess>17.)-.75*np.maximum(x.chi-1.,0.)**.5-.50*np.maximum(x.opp-x['rank']+.20,0.)-.7*(x.weak<0.)
    x=x.sort_values('score',ascending=False)
    x.to_parquet(dest,index=False)
    print(label,len(have),len(x),x.tic.nunique(),x['sign'].value_counts().to_dict(),flush=True)
    return x
def choose(x,minscore=8.5,keep=3):
    u=x[(x.near<2)&~x.done&(x.score>minscore)&(x.peak<32)&(x.nsec3>=2)&(x.weak>-2.5)&(x.ppm<5.e4)&(x.rguess<21.)]
    u=u.groupby(['tic','sign']).head(keep)
    u=u[~u.key.isin({f.stem for f in BASE.glob('*_w*.json')})]
    print('seeds',len(u),u.tic.nunique(),u.groupby(['sign',u.n3>=3]).size().to_dict(),flush=True)
    print(u[u.sign==1].drop_duplicates('tic').head(10)['tic period epoch duration rank score dr n3 tce near ppm opp'.split()].round(3).to_string(index=False),flush=True)
    return u
def run(x,n=1,src='all'):
    rd=getobs(x.tic);by={}
    for r in rd:by.setdefault(r[0],[]).append(r)
    st=time.monotonic()
    def step(p):
        j,t,u=p
        try:
            v,meta=input_data(next(u.itertuples()),by[t])
            for r in u.itertuples():
                if (BASE/(r.key+'.json')).exists():continue
                z=assess(r,v,meta)
                if z.get('pdc_lnz',0)>10:
                    print('hit',r.key,r.sign,round(r.period,6),*[round(z.get(k,0),3) for k in ['pdc_lnz','pdc_ln1','step_lnz','sap_lnz']],flush=True)
            if j%10==0:print('step',j,t,round(time.monotonic()-st,2),flush=True)
        except Exception as e:
            print('ERROR',j,t,repr(e),flush=True);traceback.print_exc(limit=3)
    with ThreadPoolExecutor(max_workers=n) as ex:list(ex.map(step,[(j,t,u)for j,(t,u)in enumerate(x.groupby('tic',sort=False))]))
    print('finished',src,len(x),time.monotonic()-st,flush=True)
if __name__=='__main__':
    label=sys.argv[1]
    x=compile(label)
    for a in sys.argv[2:]:
        s,k,n=map(float,a.split(':'));v=choose(x,s,int(k))
        if n>0:run(v,int(n),label)
