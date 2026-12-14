"""Synthetic checks at the assigned ESO discovery cadence, no measured velocities."""
from nr_model import *
def generate(name,seed):
    a=read(N/'allocation.csv.gz');x=[q for q in a if q['arm']=='D'and q['star']==name]
    groups=defaultdict(list)
    for z in x:groups[(z['instrument'],int(z['night']))].append(num(z['bjd']))
    sort=sorted(groups,key=lambda k:np.mean(groups[k]))
    t=np.array([np.mean(groups[k])for k in sort]);inst=np.array([k[0]for k in sort]);night=np.array([k[1]for k in sort])
    rng=np.random.default_rng(seed);act=rng.normal(size=(len(t),len(PROX)));e=np.where(inst=='NIRPS',1.8,2.8)
    r=next(q for q in selected()if q['target_name']==name)
    params=dict(inner=num(r['pin']),outer=num(r['pout']),mass=num(r['mass']))
    s=SimpleNamespace(star=name,pipe='synthetic',id=r['id'],params=params,inst=inst,t=t,night=night,act=act,nexp=np.ones(len(t)),err=e)
    y=.002*(t-t.mean())+9.*(inst=='HARPS')
    if name in ROT:y+=8.*direction(t,ROT[name],.8)
    if name=='GJ9066':y+=18.84*template(s.t,prior('GJ 9066 c'))
    if name=='TOI-756':y+=273.3*template(s.t,prior('TOI-756 c'))+15.*direction(t,1389.24,1.35)
    if name in LIST[:3]:
        p=periods(s);P=p[int(len(p)*.42)];A=13.;h=direction(t,P,1.15)
    else:
        q=prior(name+' b');A=q['K'];P=q['P'];h=template(t,q)
    s.y=y+A*h+rng.normal(size=len(t))*.55*e
    return s,P,A,h
def run():
    out=[]
    for j,name in enumerate(LIST):
        s,p,A,h=generate(name,72564+j);a=build(s,skip=''if j<3 else name+' b')
        z=signed(a,h);op=signed(a,-h);assert np.allclose(z,[-op[0],op[1],-op[2]])and abs(z[0]-A)<.8
        if j<3:
            q=grid(a,periods(s));best=q.p[q.gain.argmax()];assert abs(1./p-1./best)*np.ptp(s.t)<.2
        else:best=p
        out.append(dict(star=name,P=p,true=A,found=z[0],Z=z[2],inverted=op[2],maximum=best))
    write(N/'synthetic.csv',out);print([(v['star'],round(v['true'],2),round(v['found'],2))for v in out])
if __name__=='__main__':run()
