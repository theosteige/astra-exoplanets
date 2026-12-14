"""Only simulated velocities with the frozen public time labels."""
from gp_screen import *
def inject(p,mass,phase,flip,seed):
    rng=np.random.default_rng(seed);data=defaultdict(list)
    for row in read(CAL/'records.csv.gz'):
        if row['role']!='D':continue
        t=num(row['jd']);k=row['arm'];w=wave(np.array([t]),p)
        model=sum(theta[-1]*orbital(np.array([t]),theta)[0]for theta in PRIORS['paper'])
        v=np.array([np.cos(phase),np.sin(phase)])
        e=.6*JITTER[k]
        y=model+flip*amp(p,mass)*np.dot(w[0],v)+rng.normal(scale=e)+1.6*np.cos((t-EPOCH)*2.*np.pi/ROT)
        r={name:rng.normal()for name in IND[k]}
        if k=='V':r.update(bjd=t,a_rv=y,err_a_rv=e,rv=y,err_rv=e,spec_flag='0')
        elif k in 'KJ':r.update(BJD=t,RVel=y,e_RVel=e,Inst=k.lower())
        else:r.update(BJD=t,DRVmlcnzp=y,e_DRVmlcnzp=e,DRVmlc=y,e_DRVmlc=e,RVdrsnzp=y,e_RVdrsnzp=e,Flag=0,SNRDRS=80.)
        data[row['src']].append(r)
    return data
def test():
    rows=[]
    for p,mass,phase in [(52.8,3.,.8),(71.3,8.,2.12),(94.5,10.,4.9)]:
        for flip in (1,-1):
            store,_,_=reduce(inject(p,mass,phase,flip,SEED+int(p)))
            for name in TRACKS:
                a=prepare(arms(store,name));g=grid(a);pk=peaks(g,name)[0]
                zero=dict(P=p,cos=np.cos(phase),sin=np.sin(phase),K=1.)
                q=project(a,zero)
                if abs(pk['P']-p)>.20 or flip*q['z']<3.:raise ValueError(('injection',p,mass,name,flip,pk,q))
                rows.append(dict(track=name,trial_period=p,mass=mass,sign=flip,found=pk['P'],Q=pk['Q'],m=pk['m'],**q))
    z=screen(store,n=7,synthetic=True)
    if len(z['peaks'])!=24 or len(z['nulls'])!=42 or not len(z['verdict']):raise ValueError('failed run')
    return rows
if __name__=='__main__':
    out=G/'rehearsal.csv'
    if out.exists():raise ValueError('already done')
    rows=test();write(out,rows);print('PASS',len(rows))
