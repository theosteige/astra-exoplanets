"""Schedule-only approximate RV sensitivity. No measurement inputs."""
from nv_base import *
from nv_roster import hz,K
HW=Path('sporeshwo')
def planets():
    q=read(HW/'public/models.csv.gz')
    tau=[x for x in q if x['default_flag']=='1'and x['hostname']=='HD 136352']
    if len(tau)!=3:raise ValueError('model count')
    return sorted([(num(x['pl_orbper']),num(x['pl_tranmid']),num(x['pl_rvamp']))for x in tau])
def build(rows):
    # Reference white-noise grid in m/s, independent of observations. Program-dependent
    # offsets, long-term drift, all three controls and annual sinusoids projected out.
    prior={'HARPS-pre':1.5,'HARPS-post':1.5,'HIRES-post':2.0,'HIRES-pre':2.5,'PFS-post':1.5,'PFS-pre':2.0,'UCLES':3.0,'ESPRESSO':0.9,'HARPS':1.5,'NIRPS':3.}
    controls=planets();stellar=hz(1.058,.87,5664.);Ps=np.geomspace(stellar[0],stellar[3],160)
    power=[];check=[]
    for history in ['D','R']:
        x=[r for r in rows if r['arm']==history]
        if len(x)<5:continue
        tt=np.array([num(r['jd']) for r in x]);tag=np.array([r['instrument']for r in x]);u=tt-2459000.
        tv=(tt-tt.mean())/365.25
        for strategy in ['ideal','nominal','stress']:
            if strategy=='ideal':std=np.ones(len(tt))
            else:std=np.array([prior[s]for s in tag])*(1.5 if strategy=='stress'else 1.)
            def clock(p):
                y=2.*np.pi*u/p
                return np.c_[np.cos(y),np.sin(y)]
            def design(omit=None):
                terms=[(tag==z)*1. for z in sorted(set(tag))]
                terms.append(tv)
                if strategy!='ideal':terms.extend([tv**2,clock(365.25)])
                if strategy=='stress':terms.extend([clock(23.8),clock(11.9),clock(182.625),clock(27.32)]+[tv*(tag==z)for z in sorted(set(tag))])
                for j,(P,_,_)in enumerate(controls):
                    if j!=omit:terms.append(clock(P))
                a=np.column_stack(terms)/std[:,None]
                U,d,_=np.linalg.svd(a,full_matrices=False)
                return U[:,d>max(d)*1.e-10]
            for j,(p,tc,k)in enumerate(controls):
                U=design(j);q=-np.sin(2*np.pi*(tt-tc)/p)/std
                check.append(dict(role=history,case=strategy,n=len(x),p=p,k=k,z=k*np.linalg.norm(q-U@(U.T@q))))
            U=design()
            for P in Ps:
                m=clock(P)/std[:,None];g=m-U@(U.T@m)
                v=np.maximum(np.linalg.eigvalsh(g.T@g),0)
                scale=np.sqrt(v.mean())
                k3=K(3,P,.87);k10=K(10,P,.87)
                phase=np.max(np.diff(np.sort((tt%P)/P),append=np.min((tt%P)/P)+1.))
                power.append(dict(role=history,case=strategy,n=len(x),p=P,k3=k3,k10=k10,z3=scale*k3,z10=scale*k10,z10worst=k10*v[0]**.5,z10best=k10*v[1]**.5,phase_gap=phase))
    return power,check
