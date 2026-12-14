"""Synthetic velocities only, true pre-registered timing. No discovery or test observations."""
import op_test,op_screen
from op_screen import *
from scipy.stats import norm
def run(write_test=False):
    old=gate(align(assemble()));d=[r for r in old if r['possible']in ('D','D?')]
    rng=np.random.default_rng(1103326)
    data=dict(spent=[],sophie=[],cls=[]);P=43.875;phase=.34
    for r in d:
        t=r['jd'];k=r['inst'];j=ZP[k];noise=j*.55
        z=2.*np.cos((t-EPOCH)*.14);q={tag:rng.normal()for tag in IND[k]}
        y=K(8.,P)*np.cos(2.*np.pi*((t-EPOCH)/P-phase))-1.4*np.sin(2.*np.pi*(t-2456305.38)/B)+.7*np.cos(2*np.pi*(t-EPOCH)/ROT)+rng.normal(0.,noise)
        if k=='S':
            q['zpoint']=z;data['sophie'].append(dict(RV=(y+z+10200.)/1000.,e_RV=noise/1000.,BJD=t,**q))
        elif k in 'JA':data['cls'].append(dict(Inst='j'if k=='J'else'apf',RVel=y,e_RVel=noise,BJD=t,**q))
    for k in 'VN':
        g=defaultdict(list)
        for r in d:
            if r['inst']==k:g[night(r['jd'],k).item()].append(r['jd'])
        for n in sorted(g):
            t=np.mean(g[n]);noise=.6*ZP[k]
            y=K(8.,P)*np.cos(2.*np.pi*((t-EPOCH)/P-phase))-1.4*np.sin(2.*np.pi*(t-2456305.38)/B)+rng.normal(0.,noise)
            data['spent'].append(dict(inst=k,bjd=t,rv=y,err=noise,**{tag:rng.normal()for tag in IND[k]}))
    store,logs,qual=reduce(data);out={}
    for name in TRACKS:
        a=prepare(arms(store,name));g=grid(a);p=peaks(g,name)[0]
        if abs(p['P']-P)>.05:raise ValueError('P recovery')
        m=project(a,p)
        if m['z']<8. or m['reverse']>-8.:raise ValueError('sign')
        out[name]=dict(P=p['P'],K=p['K'],Q=p['Q'],m=p['m'],phase=p['phase'],aligned=m['z'],reversed=m['reverse'],recovered=True)
    # Suppress the historical control in the rehearsal only.
    old=op_test.jv_fit.recurring
    try:
        op_test.jv_fit.recurring=lambda:[dict(P=38.142,z=0.,reversed=0.)for i in range(4)]
        allrows=screen(store,9)
        assert len(allrows['verdict'])>=4 and all(r['pass_all']==0 for r in allrows['verdict'])
        for tag,key in allrows.items():
            if key and any(set(r)!=set(key[0])for r in key):raise ValueError('schema '+tag)
    finally:op_test.jv_fit.recurring=old
    out.update(software_only=True,seed=1103326,expected_period=P,expected_phase=phase,expected_mass=8.,n=len(d))
    if write_test:
        f=CAL/'rehearsal.json'
        if f.exists()or ALLOC.exists():raise ValueError('locked')
        jwrite(f,out)
    return out
if __name__=='__main__':print(run('--save'in sys.argv))
