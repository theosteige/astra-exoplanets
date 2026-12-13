from multi_fit import *
EXT=U/'external';EXT.mkdir(exist_ok=True)
LOCK=EXT/'prediction.json'
MAP={A:[758172,758450],B:[758212,758451],J:[758306,758452],G:[758050,758453]}
def freeze():
    if LOCK.exists():raise FileExistsError
    f=['reports/bright_external.md','src/multi_ext_lock.py','src/multi_fit.py','src/multi_series.py','src/hip_chain.py','src/hip_phot.py']
    rows=[]
    for t,seeds in MAP.items():
        paths=[key(t,'main',s)for s in seeds]
        f.extend(map(str,paths))
        x=pd.concat([pd.read_parquet(p)for p in paths],ignore_index=True)
        for s in ([1.,1.5,3.] if t==A else [1.]):
            d=dict(tic=t,mult=s)
            for k in ['period','epoch','k','b','hours','depth','u','v']:
                m,l,r,_,_=values(x[k]*(s if k=='period'else 1.))
                d[k]=m;d[k+'_m']=l;d[k+'_p']=r
            rows.append(d)
    path=EXT/'clocks.csv';f.append(str(path))
    tab=pd.DataFrame(rows);tab.to_csv(path,index=False)
    save(LOCK,json.dumps(dict(utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),hashes={p:sha(Path(p).read_bytes())for p in f}),indent=1).encode())
    print(tab[['tic','period','period_m','period_p','epoch','hours','depth']].round(7).to_string(index=False))
@lru_cache(None)
def check():
    a=json.loads(LOCK.read_text())
    for f,b in a['hashes'].items():assert sha(Path(f).read_bytes())==b,f
    return pd.read_csv(EXT/'clocks.csv')
def predict(t,mult=1.,n=None,seed=841166):
    check()
    x=pd.concat([pd.read_parquet(key(t,'main',s)) for s in MAP[t]],ignore_index=True)
    if n is not None:x=x.sample(n,random_state=seed).reset_index(drop=True)
    x['period']*=mult
    return x
if __name__=='__main__':freeze()

