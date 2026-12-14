"""Strictly retrospective agreement check in already used MEarth DR11 data."""
import me_score as me
from tg_plan import *
import numpy as np
ID='02530084+1652532'
def sources():
    catalog={r['tag']:r for r in me.getcsv('products.csv.gz')if r['tm']==ID}
    links=[r for r in me.getcsv('links.csv.gz')if r['tm']==ID]
    assert len(links)==len(catalog)==7
    return [(v,catalog[v['tag']])for v in links]
def read_data():
    data=[]
    for v,p in sources():
        path=me.raw_path(v)
        if me.sha(gzip.decompress(path.read_bytes()))!=p['sha256']:raise ValueError('MEarth source changed')
        data.append((me.readfile(v),int(v['tel'].replace('tel',''))))
    return data
def evaluate(r,b,phase,seed,D=4096):
    rng=np.random.default_rng(seed)
    t,p,h,c0,c1,c2,j=[float(r[k])for k in ['epoch_bjd','period','hour','v00','v01','v11','jitter_min']]
    nominal=me.guided(b,t+p*phase,p,h);sc=float(nominal['scale'])
    cycles=np.unique(np.rint((b.t-t)/p-phase))+phase
    d=rng.multivariate_normal([t,p],[[c0,c1],[c1,c2]],size=D)
    clocks=d[:,0,None]+cycles[None,:]*d[:,1,None]+rng.normal(0.,j/1440.,size=(D,len(cycles)))
    q=me.values(b,clocks,h)
    den=np.where(q.good,q.den,0.).sum(axis=1)
    prod=np.where(q.good,q.prod,0.).sum(axis=1)
    z=np.divide(prod,np.sqrt(np.maximum(den,1e-30))*sc)*int(r['sign'])
    n=q.good.sum(axis=1);snr=float(r['depth_ppm'])*np.sqrt(den)/sc
    # This is a sensitivity distribution, not a scan for the largest z.
    return dict(which=r['which'],sign=r['sign'],phase=phase,nominal_n=nominal['n'],nominal_inside=nominal['in_bins'],
                nominal_depth=nominal['depth']if nominal['n']else '',nominal_error=nominal['err']if nominal['n']else '',
                nominal_z=nominal['z']*int(r['sign'])if nominal['n']else '',draws=D,empty=int(sum(n==0)),multi=int(sum(n>=2)),can5=int(sum(snr>=5.)),can3=int(sum(snr>=3.)),expected_median=np.median(snr),expected_p95=np.quantile(snr,.95),median_z_given_coverage=np.median(z[n>0])if any(n>0)else '',draws_above_3=int(sum(z>=3.)),draws_below_minus3=int(sum(z<=-3.)))
def run():
    raw=read_data();stars=[r for r in csv_read(MT/'forecast.csv')if r['tic']==T]
    primary=next(r for r in stars if r['which']=='MS00890')
    t,p,h,c0,c1,c2,j=[float(primary[k])for k in ['epoch_bjd','period','hour','v00','v01','v11','jitter_min']]
    q=np.concatenate([a[:,0]for a,tel in raw])
    k=np.rint((q-t)/p);dt=abs(q-t-k*p)*24.
    z=(dt-.5*h)/(24.*np.sqrt(c0+2*c1*k+c2*k*k+(j/1440.)**2))
    (Q/'nearest.json').write_text(json.dumps(dict(raw=len(q),cycles=len(set(k)),closest_hours=float(min(dt)),min_sigma_from_contact=float(min(z)),within_3sigma=int(sum(z<=3.))),sort_keys=True,indent=2)+'\n')
    rows=[]
    for method in ['catalog','independent']:
        z=me.bundle(ID,method,False,raw);b=me.basis(me.light(z))
        for i,r in enumerate(stars):
            for phase in [0.,.5]:
                v=evaluate(r,b,phase,730481+2*i+int(phase*2))
                rows.append(dict(method=method,ninput=sum(len(a)for a,tel in raw),clean=len(z),bins=len(b.t),**v))
                if r['which']=='MS00890'and phase==0.:print(method,{k:(round(float(v[k]),3)if v[k]!=''else None)for k in ['empty','multi','can3','can5','expected_median','expected_p95','median_z_given_coverage','draws_above_3','draws_below_minus3']},flush=True)
    write_csv(Q/'retrospective.csv',rows)
if __name__=='__main__':run()
