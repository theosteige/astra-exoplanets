"""Chronological information conditional on assumed nightly errors, without velocity access."""
from co_join import *
from datetime import date
YR=365.2568983
def decimal(yy,mm=1,dd=1):return (date(yy,mm,dd)-date(1858,11,17)).days+2400000.5
MILE=[decimal(2007,6),decimal(2014,11)]
FIBRE=decimal(2015,6)
def obtain():
    cats=[]
    for i in range(0,226,8):
        p=C/'small'/(str(i)+'.csv')
        if raw(p.with_suffix('.json'))['extracted']!=dig(p):raise ValueError('static catalogue integrity')
        cats.extend(read(p))
    return cats
def science():
    tables=obtain();origin={norm(z['Star']):z for z in read(C/'origin.csv')}
    known=[z for z in read(C/'known.csv.gz')if z['default_flag']=='1'];out=[]
    for i,(star,tic)in enumerate(zip(NAMES,TIC)):
        cat,=[z for z in tables if z['target_name']==star and z['TIC']==tic]
        assert num(cat['sep'])<25.
        r,m,t=[num(cat[v])for v in ('Rad','Mass','Teff')]
        hz1,hz2,hz3,hz4=hz(r,m,t);h=origin.get(star,{})
        controls=[z for z in known if z['tic_id']=='TIC '+tic]
        assert len(controls)==[0,0,3,1,3][i]
        alt=num(h.get('Mass'),m)
        a=sorted([num(q['pl_orbper'])for q in controls])
        def viable(p):
            # Circular probe versus published radial extrema, mutual Hill in low-e limit.
            ap=(m*(p/YR)**2)**(1/3)
            if not a:return np.inf
            scores=[]
            for q in controls:
                pp=num(q['pl_orbper']);e=num(q['pl_orbeccen'],0.)
                ak=(m*(pp/YR)**2)**(1/3)
                planet=num(q['pl_bmasse'],num(q['pl_rvamp'])*np.sqrt(1-e*e)/K(1.,pp,m))
                hill=.5*(ak+ap)*((10.+planet)/(3.*m*332946.))**(1/3)
                scores.append((abs(ak-ap)-ak*e)/hill)
            return min(scores)
        d=np.geomspace(hz1,hz4,101);sc=np.array([viable(p)for p in d])
        out.append(dict(id='c%02d'%i,host=star,tic=tic,gaia=cat['GAIA'],hip=cat['HIP'],mass=m,radius=r,teff=t,sr=num(cat['s_Rad']),sm=num(cat['s_Mass']),st=num(cat['s_Teff']),
            inner=hz1,runaway=hz2,maxgh=hz3,outer=hz4,inner_alt=hz(r,alt,t)[0],outer_alt=hz(r,alt,t)[-1],mass_alt=alt,
            k3=K(3.,hz1,m),k10=K(10.,hz1,m),k10cool=K(10.,hz4,m),
            periods=' '.join(map(str,a)),hillfrac=np.mean(sc>np.sqrt(12.)),minimum_hill=np.min(sc)if len(a)else ''))
    return out
def exposures():
    past,unused=previous();out=read(C/'epochs.csv.gz')
    return [r for r in past if r['source']in ('rvbank2/table4','cls6')],[r for r in out if int(r['eligible'])]
def nightly(seq):
    t=np.sort(np.asarray(seq));k=grouping(t)
    return np.bincount(k,weights=t)/np.bincount(k)
def nights(a,b,s):
    old=[r for r in a if r['target']==s['host']]
    for inst in ['rvbank2/table4','cls6','HARPS','ESPRESSO','CORALIE']:
        if inst in ('rvbank2/table4','cls6'):
            rows=[r for r in old if r['source']==inst];name='discovery'if inst=='rvbank2/table4'else 'past_comparison'
            vals=[float(r['bjd'])for r in rows]
        else:
            rows=[r for r in b if r['host']==s['host']and r['inst']==inst]
            name='sealed';vals=[float(r['jd'])for r in rows]
        if not rows:continue
        if inst=='cls6':
            labels=sorted(set(x['instrument']for x in rows));t=np.array([]);area=np.array([],int)
            for j,label in enumerate(labels):
                add=nightly([t for r,t in zip(rows,vals)if r['instrument']==label])
                t=np.r_[t,add];area=np.r_[area,np.full(len(add),j)]
            rms=np.full(len(t),1.75)
        else:
            t=nightly(vals)
            if inst=='CORALIE':area=np.searchsorted(MILE,t);rms=np.take([5.,8.,3.],area)
            elif inst=='ESPRESSO':area=np.searchsorted([decimal(2019,6)],t);rms=np.full(len(t),1.)
            else:area=(t>=FIBRE).astype(int);rms=np.full(len(t),1.3)
        yield name,inst,len(rows),t,area,rms
def trig(t,p):
    phase=(t[:,None]-2456500.)*2*np.pi/np.atleast_1d(p)
    return np.stack((np.cos(phase),np.sin(phase)),axis=2)
def information(s,t,area,rms,p,stress):
    X=np.column_stack([(area==m).astype(float)for m in sorted(set(area))])
    known=list(map(float,s['periods'].split()))
    if known:X=np.c_[X,trig(t,known).reshape((len(t),-1))]
    if stress:X=np.c_[X,(t-t.mean())/YR,trig(t,YR).reshape((len(t),2))]
    w=rms**-1;WX=w[:,None]*X
    H=(trig(t,p)*w[:,None,None]).reshape((len(t),-1))
    R=(H-WX@(np.linalg.pinv(WX)@H)).reshape((len(t),len(p),2))
    return np.einsum('ipa,ipb->pab',R,R)
def stats(s,p,fisher):
    vals=np.clip(np.linalg.eigvalsh(fisher),0.,None)
    k=K(10.,p,s['mass'])
    mid=np.sqrt(vals.mean(axis=1))*k;low=np.sqrt(vals[:,0])*k
    return {k:round(float(v),4)for k,v in dict(z10most=mid.max(),z10med=np.median(mid),z3med=.3*np.median(mid),z10lowphase=np.median(low),z10_90=np.quantile(mid,.9),frac_z3above4=np.mean(mid*.3>=4.),frac_z10above4=np.mean(mid>=4.)).items()}
def windows():
    if (C/'allocation.json').is_file():raise FileExistsError
    allowed(TIMELOCK);a,b=exposures();out=[];hosts=science();counts=[]
    for s in hosts:
        p=np.geomspace(s['inner'],s['outer'],128)
        for stress in (False,True):
            for name,inst,n,t,area,rms in nights(a,b,s):
                label=s['host'];fi=information(s,t,area,rms,p,stress)
                out.append(dict(host=label,role=name,instrument=inst,stress=int(stress),n=n,nights=len(t),span=round(np.ptp(t),3),epochs=' '.join(str(sum(area==m))for m in sorted(set(area))),**stats(s,p,fi)))
            if not stress:print(s['id'],s['host'],np.round([s[v]for v in ('inner','runaway','maxgh','outer','k10','hillfrac')],2))
    write(C/'geometry.csv',out);write(C/'stellar.csv',hosts)
    return hosts,out
if __name__=='__main__':windows()
