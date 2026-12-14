"""Sensitivity of the globally separated cadence to the target mass range. No velocities."""
from sp_time import *
def config():
    h={z['target_name']:z for z in roster()};q=[]
    for i,key in enumerate(PLAN):
        x=h[key];role='science'if i<5 else 'control'
        m,r,t=[num(x[k])for k in ('mass','radius','teff')]
        if i==6:m,r,t=.162,.185,3195.
        v=hz(r,m,t)
        aug=[(.19,.224,3170.),(.29,.302,3366.),(.15,.173,3050.),(.14,.17,3078.),(.094,.118,2700.),(.18,.209,3228.),(.162,.185,3195.)][i]
        av=hz(aug[1],aug[0],aug[2]);rot=[142.6,73.,87.8,2.76,.75,4.59,145.][i]
        q.append(dict(star=key,id='s%02d'%i,role=role,mass=m,radius=r,teff=t,inner=v[0],green=v[1],maximum=v[2],outer=v[3],
                      alt_m=aug[0],alt_r=aug[1],alt_t=aug[2],alt_lo=av[0],alt_hi=av[3],rot_stress=rot))
    return q
def run():
    if (SP/'allocation.json').exists():raise FileExistsError
    stars=config();a=read(SP/'allocation.csv.gz');tab=[]
    for i,x in enumerate(stars):
        for role in ('D','R'):
            q=[z for z in a if z['id']==x['id']and z['decision']==role];night=np.array([int(z['night'])for z in q]);t=np.array([num(z['approx_bjd'])for z in q])
            unique=np.unique(night);t=np.asarray([np.mean(t[night==n])for n in unique])
            for stress in (False,True):
                p=np.geomspace(x['inner'],x['outer'],101)if i<5 else np.array([1.6339,69.57])if i==5 else np.array([2.3402,3.1542,4.1244,6.7392])
                kw=K(3.,p,x['mass'])if i<5 else np.array([5.1,4.11])if i==5 else np.array([.428,.440,.452,.221])
                Z=np.column_stack([np.ones(len(t)),(t-t.mean())/np.ptp(t)])
                if stress:Z=np.c_[Z,trig(t,[YR,x['rot_stress']]).reshape((len(t),4))]
                H=trig(t,p).reshape((len(t),-1));H=(H-Z@np.linalg.lstsq(Z,H,rcond=None)[0]).reshape((len(t),len(p),2))
                F=np.einsum('npa,npb->pab',H,H);ss=np.sqrt(np.clip(np.linalg.eigvalsh(F),0.,None))
                z1=np.linalg.norm(ss,axis=1)*kw/np.sqrt(2.)/6.
                n=1 if i<5 else len(p)
                for j in range(n):
                    sl=slice(None)if i<5 else slice(j,j+1)
                    tab.append(dict(star=x['star'],arm=role,stress=int(stress),n=len(q),nights=len(t),P='range'if i<5 else p[j],K=np.median(kw[sl]),
                         z_med=np.median(z1[sl]),zminphase_med=np.median(ss[sl,0]*kw[sl]/6.),z10_med=np.median(z1[sl])*10/3 if i<5 else '',
                         frac10_over3=np.mean(z1[sl]*10/3>=3.)if i<5 else ''))
    write(SP/'stars.csv',stars);write(SP/'power.csv',tab)
    for z in tab:
        if not z['stress']and z['arm']=='D':print(z['star'],z['P'],np.round([z['K'],z['z_med'],z['zminphase_med'],num(z['z10_med'])],2))
if __name__=='__main__':run()
