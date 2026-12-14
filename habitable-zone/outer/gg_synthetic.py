"""Simulate GJ 649 only on the provisional D epochs. Never reads flux or velocity data."""
from gg_screen import *
def inject(p,mass,phase,sign):
    g=np.random.default_rng(SEED+int(p));data=defaultdict(list)
    records=[dict(r,arm='H')for r in read(OUT/'hn.csv')if r['role']=='D']
    records+=[r for r in read(OUT/'optical.csv')if r['role']=='D']
    if len(records)!=175:raise ValueError('D')
    for row0 in records:
        t=num(row0['t']);k=row0['arm'];w=wave(np.array([t]),p)
        shape=THETA['earlier'];large=shape[-1]*orbital(np.array([t]),shape)[0]
        v=np.array([np.cos(phase),np.sin(phase)])
        e=.43*JITTER[k]
        y=large+sign*unitK(p)*mass*np.dot(w[0],v)+g.normal(scale=e)+1.2*np.cos((t-EPOCH)*2.*np.pi/ROT)
        r={name:g.normal()for name in IND[k]}
        if k=='V':r.update(bjd=t,a_rv=y,err_a_rv=e,rv=y,err_rv=e,spec_flag='0')
        elif k in 'KJ':r.update(BJD=t,RVel=y,e_RVel=e,Inst=k.lower())
        else:r.update(BJD=t-2400000.,RV=y,e_RV=e)
        data[dict(V='vis',H='gaps',K='cls',J='cls')[k]].append(r)
    return data
def test():
    results=[]
    for p,m,phase in [(55.1,3.,.9),(73.7,8.,2.1),(114.5,10.,4.7)]:
        for sign in (1,-1):
            store,_,_=reduce(inject(p,m,phase,sign))
            for name in TRACKS:
                a=prepare(arms(store,name));g=grid(a)
                pk=peaks(g,name)[0];v=project(a,dict(P=p,K=1.,cos=np.cos(phase),sin=np.sin(phase)))
                if sign*v['z']<3.:raise ValueError(('projection',p,m,name,sign,v))
                results.append(dict(track=name,P=p,m=m,sign=sign,found=pk['P'],bestQ=pk['Q'],best_m=pk['m'],**v,localized=int(abs(1./pk['P']-1./p)*np.ptp(a.t)<1.)))
    v=screen(store,n=7)
    if len(v['nulls'])!=42 or len(v['peaks'])!=24:raise ValueError('screen')
    return results
if __name__=='__main__':
    f=U/'rehearsal.csv'
    if f.exists()or ALLOC.exists():raise ValueError('previous')
    v=test();write(f,v);print('PASS',len(v),sum(x['localized']for x in v))
