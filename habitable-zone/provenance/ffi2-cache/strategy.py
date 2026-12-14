"""Aperture-free upper estimate on remaining directions. No download, no target allocation."""
import numpy as np,pandas as pd
from pathlib import Path
from scipy.spatial import cKDTree
def xyz(z,y):
    dec0=z.dec.values
    def pm(name):return z[name].fillna(0).to_numpy() if name in z else 0.
    dec=dec0+y*pm('pmdec')/3.6e6;ra=z.ra.values+y*pm('pmra')/3.6e6/np.cos(np.radians(dec0))
    a,b=np.radians(ra),np.radians(dec)
    return np.column_stack([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)])
def separation(u,v):
    return np.minimum.reduce([cKDTree(xyz(v,t)).query(xyz(u,y))[0]*206264.806 for y in [0,5,11]for t in [0,5,11]])
def counts(df,label,improve=1.):
    values={};qual=[(1.6,7,5),(2.4,7,5),(2.4,6,4),(2.4,5,3.5)]
    for size,mind,minh in qual:
        best=np.full(len(df),-np.inf);events=np.zeros(len(df));cost=np.zeros(len(df))
        rank=np.full(len(df),-1.);scores=np.full((len(df),5),np.nan)
        for j in range(-5,9):
            D=df.n.to_numpy()+min(j,0);T=max(j,0);H=df.nlate.to_numpy()-j
            z0=df.zs.to_numpy()*size**2*improve
            p=np.maximum(4.,1.25*df.p_venus.to_numpy())
            zdisc=z0*np.sqrt(np.maximum(D+.70*T,0.));ztest=z0*1.01*np.sqrt(np.maximum(H,0))
            allow=(D>=2)&(H>=2)&(j<=df.nlate.to_numpy()-df.n97.to_numpy())&((j<=0)|df.tars_ok.to_numpy())
            minimum=np.where(allow,np.minimum(zdisc/mind,ztest/minh),-1.)
            more=(minimum>best)
            best[more]=minimum[more]
            enough=(19.*(D+T)/p>=3.)&(19.*H/p>=2.)&(minimum>=1.)
            events[enough]=1
            win=enough&(minimum>rank)
            rank[win]=minimum[win];scores[win]=np.column_stack([D,T+np.zeros(len(df)),H,zdisc,ztest])[win]
        values[(size,mind,minh)]=(int(np.sum(best>=1.)),int(events.sum()))
        if label=='failed initial cuts'and size==2.4 and mind==7:
            y=df[events==1.]
            mask=(y.ruwe<1.27)&(y.ipd_frac_multi_peak<=1)&(y.tmag<=15.95)
            print('Excluded high-S/N rows',len(y),'by low galactic latitude only',int(mask.sum()),
              'latitude above 4',int((mask&(y.gal_b.abs()>4)).sum()),
              'latitude above 4 and clean RUWE<1.15, ipd=0, rad<.3',int((mask&(y.gal_b.abs()>4)&(y.ruwe<1.15)&(y.ipd_frac_multi_peak==0)&(y.rad<.30)).sum()))
            col=['source_id','name_2mass','ra','dec','pmra','pmdec','tmag','rad','mass','teff','parallax','ruwe','ipd_frac_multi_peak','gal_b','p_venus','p_mars','n','nlate','n97','gap','ours','coordinated','nearest']
            h=y[col].copy()
            h[['hypothetical_d','hypothetical_t','hypothetical_r','z_discovery_2p4','z_test_2p4']]=scores[events==1.]
            h['ref_period']=np.maximum(4.,1.25*h.p_venus)
            h['priority']=(mask&(h.gal_b.abs()>4)&(h.ruwe<1.15)&(h.ipd_frac_multi_peak==0)&(h.rad<.30))
            h['balance']=rank[events==1.]
            h['state']='metadata_only_no_assignment'
            h=h[mask].sort_values(['priority','balance'],ascending=False)
            h.to_csv('offload/plane_screen.csv',index=False)
            a=h[h.priority]
            print('High-priority 19 proxy T range',a.tmag.min(),a.tmag.max(),'median discovery and test z',a.z_discovery_2p4.median(),a.z_test_2p4.median(),'TARS required',int((a.hypothetical_t>0).sum()),'predicted z16 max-min',max(np.minimum(a.z_discovery_2p4,a.z_test_2p4))*4./9.)
            print('Among excluded high-S/N rows, how many fail each criterion (overlap)',dict(b=int((y.gal_b.abs()<=7).sum()),ruwe=int((y.ruwe>=1.27).sum()),ipd=int((y.ipd_frac_multi_peak>1).sum()),T=int((y.tmag>15.95).sum())))
    print(label,'n',len(df),values)
def run():
    allstars=pd.read_csv('metadata/eligible.csv.gz')
    roster=pd.read_csv('roster.csv')
    u=allstars[~allstars.source_id.isin(roster.source_id)].copy()
    print('Star pool',len(allstars),'roster',len(roster),'outside',len(u))
    u['gap']=separation(u,roster)
    for f in ['../outer/mearth/stars.csv.gz','../k2/design/nearby/sample.csv','../k2/design/latek/sample.csv']:
        f=Path(f);u['gap']=np.minimum(u.gap,separation(u,pd.read_csv(f)))
    # Default to exclusion around every TARS-capable member, independent of actual image use.
    a=u[(u.gap>1050)&(u.coordinated>1050)&(u.ours>1050)].copy()
    a['tars_ok']=True
    good=(a.gal_b.abs()>7)&(a.ruwe<1.27)&(a.ipd_frac_multi_peak<=1)&(a.tmag<=15.95)
    g=a[good].copy();counts(roster,'selected');counts(g,'strictly separated after same cuts')
    counts(a[~good],'failed initial cuts')
    counts(g,'hypothetical 25 percent lower noise',1/.75)
    counts(g,'hypothetical 50 percent lower noise',2.)
    counts(g[g.rad<.23],'rstar below 0.23')
    print('Excluded rows are not transit nondetections. All figures are planning proxies.')
if __name__=='__main__':run()
