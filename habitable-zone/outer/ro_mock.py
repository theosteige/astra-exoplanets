"""Synthetic data and signed injection tests on the discovery calendar only."""
from ro_run import *
def inject(periods,mass,sign,noise):
    rng=np.random.default_rng(193821+int(periods['HD']));data=defaultdict(list)
    for r in mk():
        if r['role']!='D':continue
        h=r['host'];k=r['arm'];t=np.array([r['time']])
        p=periods[h];v=wave(t,p)@np.array([.6,.8]);earth=mass*amplitude(h,p)*sign*v[0]
        planet=sum(orbital(t,x)[0]*x[-1]for x in PLANETS[h].values())
        z=planet+earth+noise*rng.normal()+.6*np.cos(2.*np.pi*(t[0]-EPOCH)/ROT[h])
        z+=dict(A=233.,B=-790.,G=461.)[k]
        rec=dict(recno=r['key'],RV=z,e_RV=max(.2,noise*.6),BJD=t[0]-2400000.)
        if h=='HD':rec.update(Inst=ARM[k])
        else:rec.update(Target=ARM[k])
        rec.update({fld:rng.normal()for fld in INDEX[h]})
        data[h].append(rec)
    return reduce(data)[0]
def test():
    out=[]
    for hd,gj in [(143.76,57.71),(226.4,88.41),(309.5,109.7)]:
        pair={'HD':hd,'GJ':gj}
        for mass in (3.,9.):
            for sign in (-1.,1.):
                store=inject(pair,mass,sign,.52)
                c,ok=controls(store)
                for h,p in pair.items():
                    a=prepare(h,listarms(store,h));g=grid(a)
                    y=peaks(g)[0];x=aligned(a,wave(a.t,p)@np.array([.6,.8]))
                    out.append(dict(host=h,period=p,mass=mass,sign=sign,K=amplitude(h,p)*mass,amplitude=x['k'],signed=x['z'],reverse=x['reverse'],good_sign=int(sign*x['z']>0.),best_P=y['P'],best_Q=y['Q'],localized=int(abs((1./p-1./y['P'])*np.ptp(a.t))<1.),control=int(ok[h])))
    return out
if __name__=='__main__':
    if sys.argv[1]=='smoke':
        data=inject(dict(HD=143.76,GJ=57.71),9.,1.,.52);t=screen(data,63);print_summary(t)
    elif sys.argv[1]=='rehearse':
        p=RO/'mock.csv'
        if p.exists()or BASE.exists():raise ValueError('duplicate')
        rows=test();write(p,rows)
        print(len(rows),[sum(x[k]for x in rows)for k in ('good_sign','localized','control')])
    else:raise ValueError('mode')
