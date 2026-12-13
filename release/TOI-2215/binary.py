"""Could direct stellar eclipses at P or 2P hide in the Gaia velocities?

Finite grid, single-lined edge-on phase convention. Permit a free slope
and offset, either sign and very large additional Gaussian scatter. No
CHIRON data. This cannot reject a blended or double-lined binary whose
measured velocities do not follow the bright star.
"""
from pathlib import Path
import csv
import numpy as np
from velocity import kepler, amplitude, data
from audit import require
R=Path(__file__).resolve().parent
def evaluate():
    g,_,_,_=data()
    t=g.bjd_tdb.to_numpy()-2457000.
    y=g.rv.to_numpy()
    s=np.hypot(1.,g.rv_error.to_numpy())
    d=np.c_[np.ones(len(t)),(t-np.mean(t))/365.25]/s[:,None]
    v=np.linalg.qr(d,mode='reduced')[0]
    H=np.eye(len(t))-v@v.T
    y=H@(y/s)
    # Sampling in e with both exact conjunction-symmetric orientations
    # included. The offset and period bracket many timing standard errors.
    e=np.repeat(np.linspace(0.,.8,81),360)[:,None]
    om=np.tile(np.deg2rad(np.arange(360.)),81)[:,None]
    def mean(u):
        E=np.arctan2(np.sqrt(1.-e*e)*np.sin(u),e+np.cos(u))
        return E-e*np.sin(E)
    m0=mean(np.pi/2-om)
    m1=mean(3*np.pi/2-om)
    results=[]
    for mult in [1,2]:
        for ds,dt in [(0.,0.),(-.00010,-.025),(.00010,-.025),(-.00010,.025),(.00010,.025)]:
            p=mult*(14.245167669+ds)
            wave=kepler(t,p,2044.13865989+dt,e,om)
            # Use an unusually massive primary and a small stellar mass
            # to give a weak binary velocity signal for this bright target.
            K=amplitude(p,1.04,.075,e,.96)
            r=(wave*K/s)@H
            b=np.sum(r*r,axis=1)
            c=np.abs(r@y)
            # Profile the semiamplitude from this minimum to infinity.
            a=np.maximum(1.,c/b)
            dl=a*c-.5*b*a*a
            phase=np.abs((m1-m0)%(2.*np.pi)-np.pi)/(2.*np.pi)
            for cut in (['all','within90min'] if mult==2 else ['all']):
                ok=np.ones(len(dl),bool)if cut=='all'else (phase[:,0]*p*1440<90.)
                k=np.argmax(np.where(ok,dl,-np.inf))
                results.append(dict(mult=mult,period=p,epoch_shift=dt,orientation=cut,points=int(sum(ok)),
                    best_e=e[k,0],best_omega=np.rad2deg(om[k,0]),min_K=K[k,0],best_delta_lnL=dl[k]))
    return results
def run(save=False):
    table=evaluate()
    path=R/'checks/mass/binary.csv'
    if save:
        # Only for the initial archive export.
        with path.open('x')as f:
            w=csv.DictWriter(f,fieldnames=list(table[0]),lineterminator='\n')
            w.writeheader();w.writerows(table)
    with path.open()as f:stored=list(csv.DictReader(f))
    require(len(table)==len(stored),'missing orbit combinations')
    for q,p in zip(table,stored):
        require(q['orientation']==p['orientation'] and int(p['mult'])==q['mult'],'grid order')
        require(abs(q['best_delta_lnL']-float(p['best_delta_lnL']))<.0005,'binary comparison')
    for m,c in [(1,'all'),(2,'all'),(2,'within90min')]:
        high=max(q['best_delta_lnL']for q in table if q['mult']==m and q['orientation']==c)
        print(f'{m}P, {c}: best direct stellar ΔlnL {high:.3f} against a slope and offset',flush=True)
if __name__=='__main__':run()
