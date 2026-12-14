"""Scientific and control labels selected by cadence and stellar metadata only."""
from kp_windows import *
from kp_guard import sky,norm,records
from nv_roster import K,hz
TARGETS=['52711','166620','219134','95735','32147','GJ3929','TOI-2274']
def run():
    if (P/'time_lock.json').is_file():raise FileExistsError
    q={x['targname']:x for x in read(P/'pool.csv')};n={x['targname']:x for x in read(P/'nights.csv')}
    bounds={x['targname']:x for x in read(P/'bounds.csv')}
    cls=json.loads(next(Path('../rv_coord/locks').glob('prongF_*.json')).read_bytes())['stars']
    rows=[];control=[]
    for j,name in enumerate(TARGETS):
        a=q[name];assert not a['excluded']
        b=bounds[name];c=n[name];assert b['n']==c['n']==a['n']
        mass,rad,temp=[num(a[key])for key in ('mass','radius','teff')]
        if name=='32147':
            r=next(x for x in cls if x['CPS']==name)
            mass,rad,temp=[num(r[key])for key in ('mass','rad','teff')]
        rho=np.hypot((num(b['rhi'])-num(b['rlo']))*np.cos(np.radians(num(a['mean_de']))),num(b['dhi'])-num(b['dlo']))*3600.
        assert np.isfinite(rho+temp+rad+mass)and rho<90.
        claim=[x for x in read(Path('quiet/defaults.csv.gz'))if a['tic']and x['tic_id']==a['tic']]
        control.extend(claim)
        p1,p2,p3,p4=hz(rad,mass,temp)
        rows.append(dict(id='k%02d'%j,role='calibration'if j==0 else 'science',label=name,host=a['host']or a['star'],tic=a['tic'],
            ra=a['mean_ra'],dec=a['mean_de'],spread_arcsec=round(rho,3),teff=temp,radius=rad,mass=mass,n=a['n'],dates=c['nights'],span=c['span'],
            pin=p1,pgh=p2,pmax=p3,pout=p4,k3_mid=K(3.,np.sqrt(p1*p4),mass),k10_mid=K(10.,np.sqrt(p1*p4),mass),claims=len(claim),prior=a['prior']))
    write(P/'hosts.csv',rows);write(P/'controls.csv',control)
    for r in rows:print(r['label'],r['host'],r['n'],r['dates'],round(r['pin'],1),round(r['pout'],1),round(r['k3_mid'],2),round(r['k10_mid'],2))
if __name__=='__main__':run()
