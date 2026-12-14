"""Role and injection geometry. All generated velocities here are synthetic."""
from dt_calendar import *
from scipy.linalg import block_diag
JD=2458000.;CYCLE=467.
def wave(t,period):
    theta=(np.asarray(t)-JD)*(2*np.pi/period)
    return np.column_stack([np.cos(theta),np.sin(theta)])
def roles():
    cal,summary,opt=inventory()
    for k,rows in [('calendar',cal),('coverage',summary),('old_dates',opt)]:exact(U/(k+'.csv'),rows)
    assert Counter(z['name']for z in cal if z['noheld'])=={'Gl445':50,'TOI2120':8}
    reserve=[z for z in cal if z['name']=='Gl445'and z['noheld']]
    assert all(not z['ep2']and not z['sp_R']and not z['jr_R']and not z['jr_extra']and not z['edge']and z['opt_gap']>1.02 for z in reserve)
    p=projections();ok={int(z['recno'])for z in opt if z['kind']=='cls'and z['spent_only']}
    keep=[v for v in p['cls']if int(v['recno'])in ok];keys=set(x for z in reserve for x in z['products'].split('|'))
    assert len(keep)==28 and all(num(r['BJD'])<SPLIT for r in keep)and len(keys)==205
    proposals=[]
    for row in p['carm']:proposals.append(dict(role='D',tag='DR1',jd=num(row['bjd']),identifier='',obs='J11476+786'))
    for row in keep:proposals.append(dict(role='D',tag='HI'+row['Inst'],jd=num(row['BJD']),identifier=row['recno'],obs=row['ObID']))
    for r in p['Gl445']:
        k=product(r['uri'])
        if k not in keys:continue
        proposals.append(dict(role='R',tag='SP',jd=.5*(num(r['mjd_start'])+num(r['mjd_end']))+2400000.5,identifier=k,obs=r['uri']))
    assert Counter((v['tag'],v['role'])for v in proposals)=={('DR1','D'):66,('HIk','D'):14,('HIj','D'):14,('SP','R'):205}
    return proposals
def series(rows):
    out={}
    for key in ('DR1','HIk','HIj','SP'):
        g=defaultdict(list)
        for r in rows:
            if r['tag']==key:g[int(r['jd']-2400000.5)].append(r['jd'])
        out[key]=np.array([np.mean(g[k])for k in sorted(g)])
    return out
def design(t,stress):
    X=[np.ones(len(t)),(t-t.mean())/np.ptp(t),*wave(t,CYCLE).T]
    if stress:X+=[*wave(t,365.2568983).T,*wave(t,CYCLE/2).T]
    a=np.column_stack(X)
    return np.eye(len(t))-a@np.linalg.pinv(a)
def simulate(groups,star):
    lo=min(float(star['pin']),float(star['alt_pin']));hi=max(float(star['pout']),float(star['alt_pout']));M=float(star['st_mass']);gen=np.random.default_rng(734450)
    p=1/gen.uniform(1/hi,1/lo,320);amp=K(1.,p,M);phase=gen.uniform(0,2*np.pi,len(p))
    out=[];cache={}
    for case,dn,hn,rn in [('nominal',2.8,4.8,4.5),('noisy',4.,6.,7.)]:
        for labels in [('DR1',),('DR1','HIk','HIj')]:
            for stress in (False,True):
                t=np.concatenate([groups[k]for k in labels]);s=groups['SP']
                B=block_diag(*[design(groups[k],stress)/(dn if k=='DR1'else hn)for k in labels]);C=design(s,stress)/rn
                noise=B@(np.where(np.arange(len(t))<len(groups['DR1']),dn,hn)[:,None]*gen.normal(size=(len(t),len(p))))
                noise2=C@(rn*gen.normal(size=(len(s),len(p))))
                raw=np.cos((t[:,None]-JD)*2*np.pi/p-phase)*amp
                raw_sp=np.cos((s[:,None]-JD)*2*np.pi/p-phase)*amp
                truth=B@raw;goal=C@raw_sp
                freq=np.linspace(1/hi,1/lo,1+int(math.ceil(10*np.ptp(t)*(1/lo-1/hi))))
                h=(t[:,None]-JD)*2*np.pi*freq
                u,v=B@np.cos(h),B@np.sin(h);u/=np.linalg.norm(u,axis=0);v-=u*np.sum(u*v,axis=0);v/=np.linalg.norm(v,axis=0)
                for mass in (3.,6.,10.):
                    opt=truth*mass+noise
                    power=(u.T@opt)**2+(v.T@opt)**2
                    idx=np.argmax(power,axis=0);best=freq[idx];qraw=np.sqrt(power[idx,np.arange(len(p))])
                    z2=[];rhos=[]
                    for i,f in enumerate(best):
                        coeff=np.linalg.lstsq(B@wave(t,1/f),opt[:,i],rcond=None)[0]
                        pred=C@wave(s,1/f)@coeff;pred/=np.linalg.norm(pred)
                        z2.append(pred@(goal[:,i]*mass+noise2[:,i]));rhos.append(pred@goal[:,i]/np.linalg.norm(goal[:,i]))
                    sig=(abs(1/p-best)*np.ptp(t)<.75)
                    both=(np.array(z2)>3.5)&(qraw>5.)
                    out.append(dict(case=case,arm='+'.join(labels),stress=int(stress),mass=mass,n=len(p),ngrid=len(freq),d_z=np.median(np.linalg.norm(truth,axis=0))*mass,r_z=np.median(np.linalg.norm(goal,axis=0))*mass,correct=int(sum(sig)),correct_over5=int(sum(sig&(qraw>5.))),both_correct=int(sum(both&sig)),r_corr=np.median(rhos),signed_transfer=np.median(z2),negative=np.median(-np.asarray(z2))))
    return out
def run():
    v=roles();g=series(v);a=simulate(g,read(U/'stars.csv')[0]);exact(U/'roles.csv',v);exact(U/'forecast_power.csv',a)
    for q in a:
        if q['case']=='nominal'and not q['stress']:print(q['mass'],q['arm'],q['ngrid'],q['correct'],q['correct_over5'],q['both_correct'],np.round([q[k]for k in ('d_z','r_z','signed_transfer')],2))
if __name__=='__main__':run()
