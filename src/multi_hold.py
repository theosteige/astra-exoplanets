"""Status of rejected-cadence windows for bright targets, fixed before analysis."""
from multi_inputs import *
D=Path('results/focused')
CF=D/'clock.csv'
LOCK=D/'hold.json'
def freeze():
    if LOCK.exists()or CF.exists():raise FileExistsError(LOCK)
    z=pd.read_csv('results/short_check/C.csv').query('typ=="pdc"').set_index('tic')
    x=[];paths=['src/multi_hold.py','reports/multi_hold.md','src/multi_inputs.py','results/short_check/C.csv','results/extra_sectors/C_lock.csv',str(CF)]
    for t in NEW:
        h=define(t);r=z.loc[t]
        assert abs(h.p-r.p)<1.e-8
        for s in h.secs:
            u=cache(t,s)
            paths.append(str(u))
            with np.load(u)as a: f=a['TIME'];q=a['QUALITY']
            for m in times(h,s,'tp'):
                jj=abs(f-m)<h.d*.5
                x.append(dict(tic=t,sec=s,p=h.p,e=h.e,d=h.d,depth=r.raw_dep,n=round((m-h.e)/h.p),tc=m,
                    exp=h.d*720.,avail=sum(jj),ok=sum(jj&(q==0)),flags=' '.join(map(str,np.unique(q[jj])))))
    df=pd.DataFrame(x);df.to_csv(CF,index=False)
    save(LOCK,json.dumps(dict(utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),hashes={f:sha(Path(f).read_bytes())for f in paths}),indent=2).encode())
    print(df.query('ok<.35*exp and avail>0')[['tic','sec','n','flags']].to_string(index=False))
def checked():
    a=json.loads(LOCK.read_text())
    for f,v in a['hashes'].items():assert sha(Path(f).read_bytes())==v,f
    return pd.read_csv(CF)
if __name__=='__main__':freeze()

