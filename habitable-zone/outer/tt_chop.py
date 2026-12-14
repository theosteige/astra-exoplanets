"""Conditional frequency degeneracy and circular chopping scale for TIC 332477926.
Deck & Agol 2015, 1411.0004 equations 10–12. No mass posterior is inferred.
"""
from tt_joint import *
from scipy.optimize import brentq
def harmonic(R,j):
    alpha=R**(-2./3.);theta=2.*math.pi*np.arange(4096)/4096.
    v=np.cos(theta);z=1.-2.*alpha*v+alpha**2
    coeff=np.cos(j*theta);b=2.*np.mean(coeff/np.sqrt(z))
    db=2.*alpha*np.mean(coeff*(v-alpha)/z**1.5)
    beta=j*(1.-1./R)
    return -alpha*(j*(beta**2+3.)*b+2.*beta*db-alpha*(j==1)*(beta**2+2.*beta+3.))/(beta**2*(beta**2-1.))
def best():
    r=max((q for q in read(V/'joint.csv') if q['mode']=='PDC' and int(q['valid'])),key=lambda x:float(x['peak']))
    return r,np.array([float(r[i])for i in ['offset','slope','A','B']]+[float(r['freq'])*120.])
def profile(row,blocks,q,x):
    d=surface(blocks,float(q['width']),float(q['ingress']));b=curve(d)
    peak=estimate(b,x)
    def delta(f):
        hold=estimate(b,np.r_[x[:4],f],frequency_range=(f,f))
        return peak.score-hold.score
    intervals=[]
    for threshold in [1.,4.,9.]:
        low=brentq(lambda f:delta(f)-threshold,x[-1]-.30,x[-1]);up=brentq(lambda f:delta(f)-threshold,x[-1],x[-1]+.30)
        intervals.append(dict(delta_chi2=threshold,lo_frequency=low/120.,hi_frequency=up/120.,period_min=float(row['period'])*120./up,period_max=float(row['period'])*120./low))
    write(V/'frequency_bounds.csv',intervals)
    _,u=offsets(x,d.n)
    return intervals
def chop(R,j,k,n,f,mass,p1,strict,b):
    # The j-th synodic harmonic aliases onto the superperiod. It cannot
    # identify the orbit if the main signal has arbitrary phase and amplitude.
    ph=np.arange(720)*2.*math.pi/720.;A=2*math.pi*(1.-1./R)*n
    F=np.zeros((len(n),len(ph)));scl=1440.*p1/(2.*math.pi*332946.*mass)
    for m in range(1,19):
        if m==j:continue
        F+=scl*harmonic(R,m)*np.sin(m*(ph[None,:]+A[:,None]))
    th=2.*math.pi*f*n
    X=np.column_stack([np.ones(len(n)),n,np.sin(th),np.cos(th)])/b['s'][:,None]
    H=X@np.linalg.inv(X.T@X)@X.T
    W=F/b['s'][:,None];Q=W-H@W
    y=b['y']/b['s'];r=y-H@y
    power=np.sum(Q*Q,axis=0);gain=r@Q
    m=np.divide(gain,np.maximum(1.e-28,power))
    m10=np.clip(m,0.,10.);z=2.*m10*gain-m10*m10*power
    return dict(max_peak_10min=10.*np.max(abs(F)),max_snr_3=3.*np.sqrt(power.max()),max_snr_10=10.*np.sqrt(power.max()),
       median_snr_10=10.*np.median(np.sqrt(power)),minimum_mass_for_5sigma=5./np.sqrt(power.max()),top_gain_under10=z.max(),best_mass_under10=m10[z.argmax()])
def main():
    row,blocks=get_inputs();q,x=best();f=x[-1]/120.;p=float(row['period'])+x[1]/(60.*1440.)
    pri=next(q for q in read(V/'primary.csv')if q['tic']==row['tic'])
    mass=float(pri['mass']);low=float(pri['pin']);high=float(pri['pout'])
    strict=[x for x in gzrows(V/'events.csv.gz')if x['id']==ID and int(x['strict'])]
    b=prepare(strict)
    bounds=profile(row,blocks,q,x);print('frequency',bounds[0])
    cases=[]
    for j in range(2,13):
        for k in range(1,min(j,5)):
            if math.gcd(j,k)>1:continue
            for sign in [-1.,1.]:
                R=j/(k+sign*f);P=p*R
                if P>220. or R<1.29:continue
                report=chop(R,j,k,b['n'],f,mass,p,strict,b)
                cases.append(dict(j=j,k=k,sign=int(sign),p1=p,period=P,hz=int(low<=P<=high),ratio=R,**report))
    write(V/'chopping.csv',cases)
    print('HZ aliases',sum(x['hz']for x in cases),'max SNR at 10 Earth masses',max(x['max_snr_10']for x in cases if x['hz']))
    for d in cases:
        if d['k']==1 and d['j']in [2,3,4]:print(*[round(float(d[k]),4)for k in ['j','k','period','max_peak_10min','max_snr_10','minimum_mass_for_5sigma','top_gain_under10']])
    e={'approx_period_d':365.2568983*math.sqrt(1.82**3/(mass+5.8*.0009546)),'max_circular_reflex_lt_sec':499.005*1.82*5.8*.0009546/(mass+5.8*.0009546),'assumed_mass_mj':5.8,'assumed_a_au':1.82,'inner_mass_solar':mass}
    (V/'astrometry_scale.json').write_text(json.dumps(e,indent=2,sort_keys=True)+'\n')
    print(e)
if __name__=='__main__':main()
