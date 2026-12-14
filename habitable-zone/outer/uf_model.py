"""Forecast TGLC discovery and independent FFI windows. Geometry and noise projections only."""
from uf_noise import *
def make():
    f=pd.read_csv(REF/'tess.csv.gz',dtype={'source_id':'str'})
    v=pd.read_csv(REF/'geo_visits.csv.gz',dtype={'source_id':'str'})
    a=pd.read_csv(Q/'calibration.csv.gz')
    blocked=set(j for r in read('redcounts/incremental.csv')for j in r['blocked'].split())
    f=f[(f.n_2m==0)&(f.group!='short')&(~f.source_id.isin(blocked))].copy()
    if not set(f.source_id)<=set(q['source_id']for q in read(REF/'directions.csv.gz')):raise ValueError('roster')
    visits={k:sorted(t.loc[t.sec<=110,'sec'].tolist())for k,t in v.groupby('source_id')}
    b=[]
    for x in f.itertuples(index=False):
        secs=visits[x.source_id]
        if int(x.total)!=len(secs)or not 1<=x.discovery<len(secs)or max(secs[:int(x.discovery)])>55:raise ValueError('timing')
        # Smooth the empirical T-mag curve using the nearest 48 published working-sample summaries.
        J=np.argsort(abs(a.tmag.to_numpy()-x.tmag),kind='stable')[:48];k=a.iloc[J]
        sig=np.sort(k.hour_ppm.to_numpy()*np.exp(.82*(x.tmag-k.tmag.to_numpy())))
        p=x.pin*(x.pout/x.pin)**((np.arange(64)+.5)/64)
        phase=(np.arange(48)+.5)/48.
        # Synthetic two-orbit observing model. No target or real time stamps.
        def window(ids):
            n=np.zeros((len(p),len(phase)))
            for sec in ids:
                for low,high in [(1.,12.2),(14.25,25.5)]:
                    off=27.3*(sec-1)
                    n+=np.floor((high+off)/p[:,None]-phase)-np.floor((low+off)/p[:,None]-phase)
            return n
        D,T=secs[:x.discovery],secs[x.discovery:];d,r=window(D),window(T)
        h=.8*1.8149*x.radius*(p/x.mass)**(1/3.)
        action=np.minimum(np.sqrt(.85*d*h[:,None])/8.,np.sqrt(.85*r*h[:,None])/5.)
        action[(d<3)|(r<2)]=0.
        row={k:getattr(x,k)for k in ('source_id','tm','ra16','dec16','pmra','pmdec','tmag','G','radius','teff','mass','pin','pout','ruwe4','galactic','hour_ppm','class4','gcns_sep')}
        row.update(learn=','.join(map(str,D)),reserve=','.join(map(str,T)),nD=len(D),nT=len(T),q10=sig[5],median=sig[24],q90=sig[43],window=(action>0).mean())
        for radius in [1.,1.6,2.,2.3,2.5]:
            threshold=.85*1e6*(.0091577*radius/x.radius)**2*action
            geom=.00465047*(x.radius+.0091577*radius)/(x.mass*(p/365.25)**2)**(1/3.)
            tag=str(round(radius*10))
            prob=np.searchsorted(sig,threshold)/len(sig)
            row['eligible'+tag]=prob.mean()
            row['mean'+tag]=(prob*geom[:,None]).mean()
            row['q50_'+tag]=((threshold>=sig[24])*geom[:,None]).mean()
            row['q10_'+tag]=((threshold>=sig[5])*geom[:,None]).mean()
        row['score']=5*row['mean16']+2*row['mean20']+row['mean23']+.25*row['mean25']
        b.append(row)
    return sorted(b,key=lambda q:(-q['score'],q['source_id']))
def save():
    if (Q/'allocation.json').exists():raise ValueError('sealed')
    r=make();write(Q/'model.csv.gz',r);a=pd.DataFrame(r)
    info=[]
    for n in (13,30,50,100,len(r)):
        u=a.head(n)
        print(n,'full D/T',u.nD.sum(),u.nT.sum(),'16/20/23/25 by q50, empirical and q10')
        for label in ('q50_','mean','q10_'):
            row={k:round(u[label+k].sum(),7)for k in ('16','20','23','25')}
            print(label,row)
            info.append(dict(stars=n,D=u.nD.sum(),T=u.nT.sum(),metric=label,**row))
    print(a[['source_id','tm','median','learn','reserve','eligible16','eligible20','eligible23','eligible25']].head(8).round(3).to_string(index=False))
    write(Q/'power.csv',info)
if __name__=='__main__':save()
