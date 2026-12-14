"""Discovery-only non-detection lookup and C18 campaign timing opportunity."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from fill_return_catalog import PLAN,OUT,emit,read,save
from fill_orbit import (MIN_P,MAX_P,GRID,TGRID,DGRID,DSTEP,CENTRE,CAD,prior_bank,penalties)
from fill_pixels_access import authorize,PLAN as PIX
from K2fov import fields
from relay_power import interval

BROAD=PLAN/'target'
EPOCH=2365.2165038233
DURATION=.11013686808265
NOMINAL=2336.2796811188


def prepare():
    x=read(PIX/'sample.csv').loc[lambda f:f.epic.eq('211407372')].iloc[0]
    years=2018.44-x.epoch
    ra=x.ra+x.pmra*years/3.6e6/np.cos(np.deg2rad(x.dec))
    de=x.dec+x.pmdec*years/3.6e6
    ch,col,row=fields.getKeplerFov(18).getChannelColRow(ra,de)
    assert int(ch)==53
    save(BROAD/'position.json',dict(ra=float(ra),dec=float(de),epic=x.epic,epoch=2018.44,
              channel=int(ch),col=float(col),row=float(row),min_guard_arcsec=float(x.guard_lower)))
    bank={'fc':prior_bank('fcor'),'sf':prior_bank('sff')}
    p=np.arange(MIN_P,59.10,CAD/8.)
    table=pd.DataFrame(dict(period=p))
    for key,v in bank.items():
        for d in [.080,.096,DURATION,.128]:
            for depth in [1800.,NOMINAL,2700.]:
                col=key+'_'+str(round(d*1000))+'_'+str(round(depth))
                profile=[]
                for delta in (-.004,0.,.004):
                    profile.append(penalties(v,np.full(len(p),EPOCH+delta),p,np.full(len(p),depth),np.full(len(p),d)))
                table[col]=np.log(np.array([.25,.5,.25])@np.exp(profile))
    emit(BROAD/'nonreturns.csv.gz',table)
    (_,hi),=interval(18)
    s=read(OUT/'orbit.csv.gz')
    results=[]
    for period in [41.0005,48.0,52.,57.,58.,58.6,63.8252,81.41845,MIN_P,MAX_P]:
        for t in [EPOCH]:
            previous=t-period
            n=np.rint((CENTRE-t)/period)
            dates=t+period*np.arange(1,46)
            vis=dates[(dates>=GRID[0])&(dates<=GRID[-1])]
            spec=dict(period_d=period,epoch_bkjd=t,earlier=previous,ncycle=int(n),predicted=t+n*period,
                n_grid=len(vis),predictions=' '.join(f'{x:.6f}'for x in vis))
            for tag in ['fc_110_2336','sf_110_2336']:
                spec[tag]=np.interp(period,p,table[tag],right=0.)
            results.append(spec)
    emit(BROAD/'examples.csv',pd.DataFrame(results))
    t=s.epoch_bkjd.values;p=s.period_d.values
    n=np.rint((CENTRE-t)/p)
    centers=t+n*p
    k=np.rint((centers-GRID[0])/DSTEP).astype(int)
    inside=(k>=0)&(k<len(GRID))
    assert np.max(n)<46
    # Explicit geometric forecasts only, without a new duty mask.
    f=pd.DataFrame(dict(epoch_bkjd=t,period_d=p,cycles=n,center=centers,in_grid=inside,radius_re=s.radius_re,
         optimistic=s.optimistic,conservative=s.conservative,small=s.radius_re<=2.5))
    emit(BROAD/'conditional.csv.gz',f)


def lookup(tc,fc_scores):
    # Linearized diagnostic aliases at the observed test time. Condition
    # on that one time only after the blind verdict has been written.
    table=read(BROAD/'nonreturns.csv.gz')
    g=read(PLAN/'prior.csv.gz')
    out=[]
    for name,ch in g.groupby('model',sort=False):
        for n in range(1,46):
            p=(tc-EPOCH)/n
            if p<MIN_P or p>MAX_P:continue
            x=np.log(ch.period_d.values)
            def at(key):return float(np.interp(np.log(p),x,ch[key]))
            key='sf_110_2336'if name=='sff'else 'fc_110_2336'
            penalty=np.interp(p,table.period,table[key],right=0.)
            occluded=0.;covered=0;possible=0;rows=[]
            for j in (-2,-1,1,2):
                t=tc+p*j
                if t<GRID[0]or t>GRID[-1]:continue
                i=int(np.rint((t-GRID[0])/DSTEP))
                possible+=1
                if not fc_scores.ok[i]:
                    rows.append(f'{t:.6f}(unavailable)')
                    continue
                covered+=1
                amp=fc_scores.d[i];err=fc_scores.sd[i]
                ell=-.5*((amp-NOMINAL)/np.hypot(err,.18*NOMINAL))**2+.5*(amp/err)**2
                ell-=np.log(np.hypot(1.,.18*NOMINAL/err))
                occluded+=np.logaddexp(np.log(.003),np.log(.997)+min(0.,ell))
                rows.append(f'{t:.6f}(z={amp/err:.3f})')
            nearest=(n==round((CENTRE-EPOCH)/p))
            # Equal log-P bins, and P*n fixed for a measured pair. The
            # Jacobian for the exact epoch hence cancels across n.
            u=at('raw')*np.exp(penalty+occluded)
            v=at('weighted')*np.exp(occluded)
            out.append(dict(model=name,n=n,period_d=p,nearest=nearest,raw=at('raw'),logmiss=penalty,additional=possible,
                tested=covered,auxiliary=' '.join(rows),other_logloss=occluded,linear_weight=u,smooth_weight=v,
                small_inside=at('joint')/max(1.e-30,at('weighted'))))
    f=pd.DataFrame(out)
    for col in ('linear_weight','smooth_weight'):
        f[col]=f[col]/f.groupby('model')[col].transform('sum')
    return f


if __name__=='__main__':
    authorize(sys.argv[1])
    prepare()
