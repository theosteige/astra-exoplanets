"""Symmetric discovery only. Every input is whitelisted by sector."""
from revisit_data import *
import mixed_search as ms
import mixed_review as mr
from recovery import ACTUAL,evaluate,epochs
import warnings
S=AUDIT/'scan'
def hashlist(data):return digest('\n'.join(m['sha256']for m,*_ in data).encode())
def scan(r,data,mask=(),inject=None):
    df=ms.discover(r,data,nmax=10,nsmax=52,mask=mask,inject=inject)
    if not len(df):return pd.DataFrame(columns=['tic','sign','kind','rank']+ms.KE+['rp','dr','flux','sources','nvisit'])
    df['sources']=hashlist(data)
    df['nvisit']=len(data)
    return df
def positives():
    rows=[]
    for r in verify()[2].itertuples(index=False):
        data=control(r)
        mask=ms.CONTROL_MASK.get(r.tic,[])
        name,p,t0,dh=ACTUAL[r.tic]
        times=epochs(data,p,t0,dh/24)
        df=scan(r,data,mask)
        for sign in (1,-1):
            ev=evaluate(df,p,t0,dh/24,sign,times)
            rows.append(dict(tic=r.tic,star=name,observed=len(times),sign=sign,nmask=len(mask),sources=hashlist(data),**ev))
            print(name,len(times),sign,ev['rank'],ev['full'],round(ev['peak_z'],2),flush=True)
    pd.DataFrame(rows).to_csv(HERE/'controls_recovered.csv',index=False)
def inject(d=72):
    # pre-ordered evenly in discovery rank, polarity paired on exactly the same visible passages
    c=verify()[0]
    rows=[]
    for i in np.linspace(0,len(c)-1,d,dtype=int):
        r=next(c.iloc[i:i+1].itertuples(index=False))
        if not compact(r.tic).is_file():continue
        data=load(r.tic);rng=np.random.default_rng(725457*int(r.tic))
        for j in range(100):
            p=np.exp(rng.uniform(np.log(r.prv*1.01),np.log(min(r.pem,r.prg*2.))))
            t0=1400+p*rng.random()
            dur=r.td/24*(p/r.prg)**(1/3)*np.sqrt(1-rng.uniform(0,.8)**2)
            times=epochs(data,p,t0,dur)
            if len(times)>=3 and len(set(v for u,v in times))>=2:break
        else:continue
        for radius in (1.,1.6,2.4):
            amp=1.e6*(radius/(109.076*r.rad))**2
            for sign in (1,-1):
                df=scan(r,data,inject=(p,t0,dur,amp*sign))
                ev=evaluate(df,p,t0,dur,sign,times)
                rows.append(dict(tic=r.tic,observed=len(times),sign=sign,radius=radius,period=p,btjd=t0,hours=dur*24,ppm=amp*sign,sources=hashlist(data),**ev))
        print(i,r.tic,len(rows),flush=True)
    out=pd.DataFrame(rows)
    out.to_csv(HERE/'paired_injections.csv',index=False)
    print(out.groupby(['sign','radius']).full.agg(['mean','sum','count']))
def file(t):return S/f'{t}.csv.gz'
def gather(r,data):
    df=scan(r,data)
    z=io.BytesIO();df.to_csv(z,index=False,compression={'method':'gzip','mtime':0},float_format='%.12g')
    save(file(r.tic),z.getvalue())
    return len(df)
def batch():
    S.mkdir(exist_ok=True,parents=True)
    x=verify()[0]
    ms.kernel();t0=time.monotonic()
    lines=0;ng=0
    for r in x.itertuples(index=False):
        if file(r.tic).exists() or not compact(r.tic).is_file():continue
        try:
            n=gather(r,load(r.tic));lines+=n;ng+=1
            if ng%30==0 or ng<4:print(r.tic,ng,lines,round(time.monotonic()-t0,2),flush=True)
        except Exception:print('failed',r.tic,traceback.format_exc()[-530:],flush=True)
    print('done',len(list(S.glob('*.csv.gz'))),ng,lines,round(time.monotonic()-t0,2),flush=True)
def ranking():
    x=verify()[0].copy()
    x['sectors']=x.used;x['ffi_train']='';x['ffi_test']=x.available;x['ntest']=x.navail;x['reserve']=''
    # Isolated module references to prevent writing in the preceding search.
    ms.BOTH=S
    mr.OUT=AUDIT
    ms.records=lambda r:load(r.tic)
    z=mr.gather(x)
    if not len(z):raise RuntimeError('empty')
    pool=mr.keep(z)
    print('stars',z.tic.nunique(),'sequences',len(z),'retained',len(pool),pool.tic.nunique(),flush=True)
    print(pool.groupby(['sign','kind']).strength.agg(['count','median','max']))
    t=mr.assess(x,pool)
    t.to_csv(AUDIT/'assessment_rank.csv.gz',index=False)
    print(t.groupby(['sign','kind']).rating.agg(['count','median','max']))
    for sign,g in t.groupby('sign'):
        print(g.drop_duplicates('tic').head(7)[['tic','kind','sign','P','D','rp','flux','p_n','p_z','p_drop','p_chi','q_z','s_z','rating']].round(3).to_string(index=False))
if __name__=='__main__':
    {'control':positives,'run':batch,'inject':inject,'rank':ranking}[sys.argv[1]]()
