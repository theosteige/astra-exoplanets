"""Offline numerical test on synthetic observations at the authorized discovery cadences."""
from sp_scan import *
def generated(star,dates,seed):
    c=next(r for r in read(SP/'stars.csv')if r['star']==star)
    par={k:num(v)for k,v in c.items()if k not in ('role','star','id')}
    a=sorted([z for z in dates if z['star']==star and z['decision']=='D'],key=lambda v:num(v['mjd']))
    n=np.unique([int(v['night'])for v in a])
    times=np.array([np.mean([num(v['approx_bjd'])for v in a if int(v['night'])==j])for j in n])
    rng=np.random.default_rng(seed)
    act=rng.normal(0.,1.,(len(times),len(PROXIES)));act[:,0]=np.sin(2*np.pi*(times-REF)/YR)
    s=SimpleNamespace(star=star,t=times,night=n,id=c['id'],params=par,act=act,err=np.full(len(n),2.),pipe='primary',nexp=np.full(len(n),4.))
    P=gridperiods(s);j=int(.62*len(P));inphase=direction(s.t,P[j],.36)
    rv=15.*inphase+2.*act[:,0]+1.25*act[:,1]+rng.normal(0.,1.,len(n))
    return s,rv,P,j
def run():
    dates=read(SP/'allocation.csv.gz');table=[]
    for i,name in enumerate(PLAN[:5]):
        s,y,p,j=generated(name,dates,20714+i);s.y=y
        a=build(s);z=grid(a,p);checks=test_basis(a,z);q=split_periods(p,z,s.t)
        if abs(p[q[0]]**-1-p[j]**-1)*np.ptp(s.t)>.15:raise ValueError('input recovery')
        x=peak(a,p[j]);h=sign(a,p[j],.36)
        if abs(x['K']-15.)>1.5 or abs(h['projected']-15.)>1.5 or h['Z']<8.:raise ValueError('directional injection')
        null=nulldraw(a,z,q,7,draws=255)
        if null[0]['adjusted']>.05:raise ValueError('weekly null')
        row=dict(star=name,n=len(s.t),true_period=p[j],returned=p[q[0]],amp=x['K'],Z=h['Z'],opposite=h['reversed_Z'],max_error=max(z['gain_err']for z in checks),adjusted=null[0]['adjusted'])
        table.append(row);print(name,np.round([row[k]for k in ('true_period','returned','amp','Z','adjusted')],5))
    write(SP/'synthetic.csv',table)
if __name__=='__main__':run()
