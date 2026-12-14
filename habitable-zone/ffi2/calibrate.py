"""Fixed, published-ephemeris control comparison. Alternatives from identical exposures."""
from tars_controls import *
import pandas as pd
def signal(t,y):
    ix=np.isfinite(t)&np.isfinite(y);t=t[ix];y=y[ix].astype(float);y=1-y/np.median(y)
    sig=1.4826/np.sqrt(2)*np.median(abs(np.diff(y)-np.median(np.diff(y))))
    dt=np.median(np.diff(t));f=np.clip(y,-6*sig,6*sig)
    return t,f,sig,dt
def test(t,y,e):
    t,f,sig,dt=signal(t,y);d=e['duration'];p=e['period'];ep=e['epoch']
    obs=[]
    for k in np.arange(np.ceil((t[0]-ep)/p),np.floor((t[-1]-ep)/p)+1):
        x=(t-ep-k*p)/d
        cut=abs(x)<3.
        x=x[cut];r=f[cut]
        if len(x)<7 or min(sum(x<-.68),sum(x>.68))<2 or sum(abs(x)<.55)<.32*d/dt:continue
        h=np.clip((.5-np.abs(x[:,None]+np.linspace(-.44,.44,9)[None,:]*dt/d))/.12,0,1).mean(axis=1)
        a=np.column_stack([x,x*0+1])
        h-=a@np.linalg.lstsq(a,h,rcond=None)[0]
        if h@h<.01:continue
        obs.append((h@r/sig**2,h@h/sig**2))
    return sig*np.sqrt(24*dt)*1e6,obs
def run():
    stars=controls();rows=[]
    for g,s,c,h,t in jobs():
        p=C/f'{g}_{s}.fits.gz'
        if not p.exists():continue
        e=stars[g];y,hd=parse(gzip.decompress(p.read_bytes()),g,s,c,h,t)
        with np.load(F/f'train/{g}.npz')as a:
            x=a[str(s)];x=x[x['f']==0]
        for key,times,data in [('TARS',y.t,y.y),('TGLC aperture',x['t'],x['a']),('TGLC PSF',x['t'],x['p'])]:
            if (np.isfinite(times)&np.isfinite(data)).sum()<100:continue
            sig,obs=test(times,data,e)
            z=np.sum(obs,axis=0) if obs else [0.,0.]
            rows.append(dict(g=g,name=e['name'],sec=s,source=key,sigma=sig,a=z[0],w=z[1],nevent=len(obs)))
    df=pd.DataFrame(rows);df.to_csv('controls/comparison.csv',index=False)
    for (n,m),v in df.groupby(['name','source']):
        a,b=v.a.sum(),v.w.sum()
        print(n,m,len(v),'events',v.nevent.sum(),'sigma_hour',round(v.sigma.median()),'depth_ppm',round(a/b*1e6)if b else None,'z',round(a/np.sqrt(b),2)if b else None)
    p=df.pivot(index=['name','sec'],columns='source',values='sigma')
    print('TARS / min(TGLC) median white noise',np.median(p['TARS']/p[['TGLC aperture','TGLC PSF']].min(axis=1)))
if __name__=='__main__':run()
