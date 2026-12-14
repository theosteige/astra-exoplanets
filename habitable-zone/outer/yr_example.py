"""Synthetic full signed checks on discovery calendars, using no observed values."""
from yr_scan import *
from yr_power import nights
def synthetic(sign):
    periods={S:12.343,G:25.103,A:151.48};sets=defaultdict(list)
    pt=nights(read(MASK/'schedule.csv.gz'))
    ctr=read('joint1151/potential.csv')
    pt[C,'D','SP']=np.unique([np.mean([num(v['approx_jd'])for v in ctr if v['star']==C and v['night']==x['night']])for x in ctr if x['star']==C])
    for (star,role,inst),t in pt.items():
        if star not in ACTIVE+[C] or role!='D':continue
        if star==C:y=17.*ctrl_wave(t)
        else:
            p=periods[star];K=strength(star,p)*7.
            y=sign*K*(template(t,p)@np.asarray([.8,.6]))
            if star==G:y+=2.*template(t,14.628)[:,0]
            if star==A:y-=5.*np.sin((t-2458589.9)*2.*np.pi/86.58)
            if star==S:y+=5.*template(t,2.704)[:,0]
        y+=.1*np.sin(t*2.173)
        for pipe in ['primary','alternate','equal','minus','ccf','untrimmed']:
            sets[star,pipe].append(Bag(star=star,inst=inst,t=t,y=y,e=np.full(len(t),.65),act={'mock':np.cos(t*.738)}))
    return sets,periods
def demo():
    checks=[]
    for sign in [1,-1]:
        sets,truth=synthetic(sign)
        if sign==1:
            summary=scan(sets,31)
            if set(summary)!={'controls','peaks','calibration','stress','activity','aliases','transfer','leaveout','injections','screen'}:raise ValueError('simulation coverage')
        for k,p in truth.items():
            g=grid(k,problem(sets,k));top=peaks(g)[0]
            gap=abs(1./p-1./top['P'])*g.span
            z=directed(g.ls,lambda t:template(t,p)@np.asarray([.8,.6]))
            if gap>=.12 or abs(top['M']-7.)>.45 or sign*z['amp']<=0.:raise ValueError('synthetic '+str((k,top['P'],gap,top['M'],z['amp'])))
            checks.append(dict(star=k,sign=sign,truth=p,recovered=top['P'],mass=top['M'],**z))
    return checks
if __name__=='__main__':
    q=demo();print(q)
