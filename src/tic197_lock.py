"""Preserve a compact subset of the TESS-only WT813 posterior for ground surveys."""
from tic197_windows import *
import hashlib
D=OUT/'ground';D.mkdir(exist_ok=True)
def savepred():
    tags=['main-emp'];n=2048
    manifest=[]
    for tag in tags:
        for f in files(tag):
            manifest.append(dict(path=str(f),sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
        s=readfit(tag)
        u=(np.arange(n)+.5)/n
        h=s.iloc[np.searchsorted(np.cumsum(softmax(s.logwt.values)),u)]
        cols=['epoch','period','dur','k','b','a','e','om','u','v','M','R','Rp']
        t=h[cols].reset_index(drop=True)
        r=D/'tess_draws.csv'
        t.to_csv(r,index=False,float_format='%.15g')
        assert len(t)==2048
        n0=np.arange(-137,98);x=t.epoch.to_numpy()+n0[:,None]*t.period.to_numpy()
        l,b,u0=np.quantile(x,[.025,.5,.975],axis=1)
        y=pd.DataFrame(dict(n=n0,center_utc=readable(utc(b+2457000.)),center_btjd=b,q025=l,q975=u0,
           dur_h=np.median(t.dur),first_btjd=np.median(x-t.dur.values/48.,axis=1),last_btjd=np.median(x+t.dur.values/48.,axis=1)))
        r2=D/'tess_times.csv';y.to_csv(r2,index=False,float_format='%.11f')
        for a in [r,r2]:manifest.append(dict(path=str(a),sha256=hashlib.sha256(a.read_bytes()).hexdigest()))
        (D/'prediction_inputs.json').write_text(json.dumps(manifest,indent=2))
        print(y[y.n.between(-18,-6)][['n','center_utc','center_btjd']].round(6).to_string(index=False))
        print(manifest[-2])
if __name__=='__main__':savepred()
