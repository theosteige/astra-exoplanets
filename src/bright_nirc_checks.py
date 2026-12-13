"""Evaluate two sky positions in native NIRC2 images. Check for wavelength scaling."""
from bright_nirc import *
from scipy.signal import fftconvolve
from bright_keck import N as sid
def points(date):
    a=pd.read_csv('data/gaia/dr4_28116365_125.csv.gz')
    p=a[a.source_id==2355423016462279552].iloc[0];q=a[a.source_id==sid].iloc[0]
    d0=np.array([(q.ra-p.ra)*np.cos(np.radians(p.dec)),q.dec-p.dec])*3600.
    dg=d0+coord(q,date)-coord(p,date)
    return dict(gaia=dg*[-1,1]/S,inner=np.array([9.0,21.0]),side=np.array([23.,3.]))
def matched(a,n=7):
    a=a.astype('f8')
    k=a[N-n:N+n+1,N-n:N+n+1].ravel()
    y,x=np.mgrid[-n:n+1,-n:n+1].reshape(2,-1).astype(float)
    B=np.column_stack([np.ones_like(y),y,x,y*y,x*x,x*y])
    u=k-B@np.linalg.lstsq(B,k,rcond=None)[0];u/=u@k
    c=fftconvolve(np.nan_to_num(a),u.reshape(2*n+1,2*n+1)[::-1,::-1],mode='same')
    assert abs(c[N,N]-1.)<1.e-5
    return c
def ranks(name,a,typ,k,xy):
    x,y=xy
    r=np.hypot(x,y);s=round(r)
    c=matched(a)
    m=(abs(RR-r)<max(3.,r*.045))&(RR<238)
    mu=np.median(c[m]);noise=1.4826*np.median(abs(c[m]-mu))
    at=interp(c,[[N+y],[N+x]],order=1)[0]-mu
    test=(np.hypot(XX-x,YY-y)<(4.8 if r>100 else 3.4))
    j=np.argmax(np.where(test,c,-np.inf))
    z=(c-mu)/noise
    comp=(c==maximum_filter(c,6))&m
    return dict(name=name,method=typ,site=k,x=x,y=y,at=at,sigma=noise,z=at/noise,best_x=XX.flat[j],best_y=YY.flat[j],
             peak=c.flat[j]-mu,zpeak=z.flat[j],larger=int((comp&(c>=c.flat[j])).sum()),ntop=int(comp.sum()),
             best_mag=-2.5*np.log10(max(c.flat[j]-mu,1.e-8)),local_5=-2.5*np.log10(noise*5))
def main():
    rows=[]
    for f in sorted(O.glob('*_AO.npz')):
        name=f.stem[:-3]
        date='2021-08-28T13:18:00'if name.startswith('202108')else'2021-09-27T12:25:00'
        pts=points(date)
        lam=dict(K=2.196,H=1.633,J=1.248,Y=1.018)[name[-1]]
        pts['scaled']=pts['inner']*lam/2.196
        raw=np.load(f)
        for typ in ['avg','med']:
            a=raw[typ]
            for k,xy in pts.items():rows.append(ranks(name,a,typ,k,xy))
    u=pd.DataFrame(rows);u.to_csv(O/'checks.csv',index=False)
    p=u.query('method=="avg" and site!="side"')
    print(p[['name','site','z','zpeak','best_x','best_y','larger','best_mag','local_5']].round(3).to_string(index=False))
if __name__=='__main__':main()
