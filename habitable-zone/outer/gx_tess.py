"""Compare a TGLC discovery prefix against disjoint later sectors from released geometry only."""
from gx_active import *
import pandas as pd
from scipy.special import gammainc
def scenarios():
    safe();geo=json.loads((U/'geometry.json').read_bytes())
    for x in geo['files']:
        if dig(U/('geo_'+x['name']+'.csv.gz'))!=x['subset']:raise ValueError('geometry')
    a,v,g=[pd.read_csv(U/(q+'.csv.gz'))for q in ('geo_stars','geo_visits','matched')]
    t=g.merge(a,validate='one_to_one',on='source_id')
    if len(t)!=len(a)or v.duplicated(['source_id','sec']).sum():raise ValueError('duplicates')
    for key,lo,hi in [('n',1,55),('nT',56,96),('nL',97,110),('n111',111,111)]:
        counts=v[v.sec.between(lo,hi)].groupby('source_id').size();assert(t.source_id.map(counts).fillna(0)==t[key]).all()
    d=t[(t.total>=3)&(t.n>=2)&(t.tmag<15.95)&(t.guard>400.)&(t.gcns_sep>65)&(abs(t.galactic)>7.)&(t.ipd_frac_multi_peak<=1)&(t.ruwe4<1.27)].copy()
    d['discovery']=np.minimum(d.n,np.maximum(2,np.round(.60*d.total).astype(int)));d['test']=d.total-d.discovery
    R,M,V,H,early,late,mag,b,north,n,dec=[d[k].to_numpy()for k in ('radius','mass','pin','pout','discovery','test','tmag','galactic','north','n','dec16')]
    u=mag-14;beta=np.array(geo['beta'])
    sigma=np.maximum(330.,np.exp(np.column_stack([u*0+1,u,np.maximum(0.,u)**2,(abs(b)<22),(abs(b)<12),north/np.maximum(n,1),dec<-50])@beta))
    d['hour_ppm']=sigma
    periods=V[:,None]*(H/V)[:,None]**((np.arange(32)+.5)/32.)
    dur=.80*1.8149*R[:,None]*(periods/M[:,None])**(1./3.)
    d1,t1=[19.*x[:,None]/periods for x in (early,late)]
    cov=gammainc(3,d1)*gammainc(2,t1)
    out=[]
    for rp in [1.,1.6,2.,2.5]:
        key=str(round(10*rp));depth=.85e6*(.0091577*rp/R)**2
        zd,zt=[depth[:,None]*np.sqrt(dur*x)/sigma[:,None]for x in (d1,t1)]
        d['zD'+key]=np.median(zd,axis=1);d['zT'+key]=np.median(zt,axis=1)
        geom=.00465047*(R[:,None]+.0091577*rp)/(M[:,None]*(periods/365.25)**2)**(1./3.)
        for scale in [.7,1.,1.5]:
            ok=(zd>=8*scale)&(zt>=5*scale)
            e=np.mean(geom*ok*cov,axis=1)
            out.append(dict(radius=rp,noise_scale=scale,qualify_any=int(sum(ok.any(axis=1))),qualify_half=int(sum(ok.mean(axis=1)>=.5)),expect=float(e.sum())))
            if scale==1.:d['w'+key]=e
    d['priority']=5*d.w16+2*d.w20+d.w25
    d=d.sort_values(['priority','source_id'],ascending=[False,True]);write(U/'tess_power.csv',out)
    write(U/'tess.csv.gz',d.to_dict('records'))
    print('TESS geometric',len(t),'passes',len(d),'D',d.discovery.sum(),'T',d.test.sum(),'top',len(d[d.priority>0]))
    for r in out:
        if r['noise_scale']==1.:print(r)
    print(d[['discovery','test','pin','tmag','hour_ppm','zD16','zT16','zD25','zT25']].quantile([.1,.5,.9,1.]).round(1).to_string())
    print('top 100 totals',d.iloc[:100][['discovery','test','w16','w20','w25']].sum().to_dict())
if __name__=='__main__':scenarios()
