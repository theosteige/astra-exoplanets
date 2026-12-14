"""Additional positional masks received while preparing the discovery registration."""
from yr_mask import *
def audit():
    goals=[]
    for path,gaia,tic in [('../ttv/wide/identity.csv','GaiaDR3','TIC'),('../k2/tmp/left/directions.csv','Gaia','tid')]:
        f=Path(path);h=dig(f);rows=read(f)
        if '/k2/'in path and h!='c1ce529d05a9db88e730eb61f6aa1b252e4823ebc044cb944cb0a39b0ff69fdf':raise ValueError('guard digest')
        for s in read(YR/'stars.csv'):
            if any(s['tic']==r[tic]or s['source_id']==r[gaia]for r in rows):raise ValueError('shared ID')
            dt=np.array([-17.,-16.,-1.,0.,3.,4.,7.,9.,11.])
            def sep(r):
                a=num(r['ra16']);b=num(r['dec16'])
                x=a+dt*num(r['pmra'],0.)/3600000./np.cos(np.radians(b));y=b+dt*num(r['pmdec'],0.)/3600000.
                return min(float(np.min(sj.angle(s,x,y,2016.+yr)))for yr in dt)
            q=[sep(r)for r in rows]
            if not np.isfinite(q).all()or min(q)<400.:raise ValueError('sky')
            goals.append(dict(star=s['hostname'],guard=path,digest=h,n=len(rows),min_arcsec=min(q)))
        print(path,len(rows),min(r['min_arcsec']for r in goals if r['guard']==path))
    save('late_guard.csv',goals)
if __name__=='__main__':audit()
