"""Pre-access synthetic check of common-phase, sign and pressure tests on actual discovery times."""
from nd_scan import *
TRUTH={BA:16.137,LA:37.983}
def sample_sign(sgn):
    rows=read(CAL);samples=defaultdict(list)
    for k in ACTIVE:
        for inst in ('N','V'):
            groups=defaultdict(list)
            for r in rows:
                if r['star']==k and r['inst']==inst and r['role']=='D':groups[r['night']].append(num(r['jd']))
            t=np.array(sorted(np.mean(v)for v in groups.values()))
            z=7.*strength(k,TRUTH[k])*(template(t,TRUTH[k])@np.array([.8,.6])) if k in TRUTH else np.zeros(len(t))
            y=PSTAR[k][1]*known_wave(k,t)+sgn*z+.1*np.sin(t*2.173)+(t-2459000.)*.006
            act={'mock'+str(j):np.cos(t*(.738+j*.55))for j in range(3)}
            for pipe in ['primary','alternate','equal','untrimmed','dvrms','strict']:
                samples[k,pipe].append(Bag(star=k,inst=inst,t=t,y=y,e=np.full(len(t),.65),act=act))
    return samples
def demo():
    checks=[]
    for sign in [1,-1]:
        sets=sample_sign(sign)
        if sign==1:
            summary=scan(sets,31)
            for r in summary['controls']:
                if r['star']==NE and r['inst']=='combined'and not r['passes']:raise ValueError('planet control')
        for k,p in TRUTH.items():
            g=grid(k,problem(sets,k));top=peaks(g)[0]
            gap=abs(1./p-1./top['P'])*g.span
            z=directed(g.ls,lambda t:template(t,p)@np.asarray([.8,.6]))
            if gap>=.12 or abs(top['M']-7.)>.45 or sign*z['amp']<=0.:raise ValueError('synthetic '+str((k,top['P'],gap,top['M'],z['amp'])))
            checks.append(dict(star=k,sign=sign,truth=p,recovered=top['P'],mass=top['M'],**z))
    return checks
if __name__=='__main__':
    c=demo();save('demo.csv',c);print('PASS',len(c))
