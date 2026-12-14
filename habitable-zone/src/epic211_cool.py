"""Fresh orbital scrambles, tests of response bias and low-mass secondary hosts.

An extension of the original registered population, not another observation.
A uniform proposal in stellar mass is paired with two cooling/brightness laws.
The band-specific luminosity affects both the astrometric photocenter and
the achievable image contrast. Keep the same physical orbit throughout.
"""
from epic211_motion import *
COOL=WORKING/'cool'
STAT=OUT/'low_mass'
LIB=TOP/'review211/refs'
POP={'ultra':(.075,.10,16,761429),'normal':(.10,M1,17,47187)}
def model(age=5.,kind='GAIA'):
    rows=[];use=False
    for line in (LIB/f'BHAC15_iso.{kind}').read_text().splitlines():
        s=line.strip()
        if s.startswith('!  t (Gyr) ='):use=float(s.split('=')[-1])==age
        if use and s and not s.startswith('!'):
            vals=[float(x)for x in s.split()]
            if .065<=vals[0]<=.55:rows.append(vals)
    a=np.array(rows);assert len(a)>10 and np.min(a[:,0])<=.075
    return lambda k:PchipInterpolator(np.log10(a[:,0]),a[:,k])
def luminosity(m):
    g=calib()
    mg=g(np.log10(m))-g(np.log10(M1))
    bh5=model(5.)(22);bh1=model(1.)(22);bh10=model(10.)(22)
    x=np.log10(m)
    y5=bh5(x)-bh5(np.log10(M1))
    y1=bh1(x)-bh1(np.log10(M1))
    y10=bh10(x)-bh10(np.log10(M1))
    assert np.isfinite([mg,y5,y1,y10]).all()
    # Do not extrapolate the empirical relation below its actual table.
    mg=np.where(m<.078,y5,mg)
    return mg,y5,y1,y10
def population_extra(key):
    lo,hi,n,seed=POP[key]
    t=population(n,seed)
    mass=lo+(hi-lo)*(t.m2-.1)/(M1-.1)
    t['m2']=mass;t['q']=mass/M1;t['p']=np.sqrt(t.a**3/(M1+t.m2))
    t['dg'],t['bh'],t['young'],t['old']=luminosity(t.m2.to_numpy())
    t['weak_dg']=np.maximum.reduce([t.dg*1.15,t.bh,t.old,t.young])
    t['bright_dg']=np.minimum.reduce([t.dg*.85,t.bh,t.old,t.young])
    # No use of synthetic low-mass extrapolations in pre-existing blend columns.
    t=t.drop(columns=['blend_m1','blend_dg','blend_p'])
    return t
def solve(key):
    tr,dat,idx=prepare()
    g=population_extra(key)
    en=ProjectedLikelihoodEngine(tr,tr.err_cal_mas.to_numpy())
    hi=ProjectedLikelihoodEngine(tr,tr.err_p90_mas.to_numpy())
    yr=np.r_[tr.t_yr.to_numpy(),2007.86-TREF,2016.059-TREF]
    out=[]
    for i in range(0,len(g),2048):
        t=g.iloc[i:i+2048].copy()
        e,n=xy(t,yr);r=np.hypot(e,n)
        t['cfht']=r[:,-2];t['ukirt']=r[:,-1]
        t['minimum']=r[:,:-2].min(axis=1)
        t['maximum']=r[:,:-2].max(axis=1)
        # The smallest absolute center-of-light displacement in the entire
        # contrast interval. Include exact cancellation for a nearly equal pair.
        dmin=t.bright_dg.to_numpy();dmax=t.weak_dg.to_numpy()
        eq=-2.5*np.log10(t.q.to_numpy())
        near=np.clip(eq,dmin,dmax)
        for col,engine,dm in [('actual',en,t.dg.to_numpy()),('nominal',hi,t.dg.to_numpy()),('alt',hi,near),
                              ('faint',hi,dmax),('bright',hi,dmin)]:
            a,b=astrom(t,engine,tr,e[:,:-2],n[:,:-2],dm)
            t[col+'_dc']=a
            if col=='alt':t['power']=b
        # Minimum over all allowed luminosities, including the quadratic
        # stationary point of the position residual as a function of photocenter.
        z=e[:,:-2]*hi.sin_psi+hi.cos_psi*n[:,:-2]
        dw=z*hi.inv_e[None,:];dw-= (dw@hi.Q0)@hi.Q0.T
        amp=np.sum(dw*dw,axis=1);cov=abs(dw@hi.rw)
        fmin=abs(t.q.to_numpy()/(1+t.q.to_numpy())-1./(1+10**(.4*near)))
        fhi=np.maximum(*[abs(t.q.to_numpy()/(1+t.q.to_numpy())-1./(1+10**(.4*u)))for u in (dmin,dmax)])
        f=np.clip(cov/amp,fmin,fhi)
        t['minimum_dc']=amp*f**2-2*f*cov
        assert (t.minimum_dc<=t.alt_dc+1.e-5).all()
        out.append(t)
    h=pd.concat(out,ignore_index=True)
    h['measure']=(h.minimum_dc<36.)&(h.minimum<760.)
    h.to_parquet(COOL/f'{key}.parquet',index=False,compression='zstd')
    print('design',key,len(h),int(h.measure.sum()),h.dg.min(),h.dg.max(),h.weak_dg.max(),flush=True)
def rerun(key):
    h=pd.read_parquet(COOL/f'{key}.parquet')
    chk=population_extra(key);assert h[chk.columns].equals(chk)
    g=h[h.measure].reset_index(drop=True)
    tr,dat,idx=prepare()
    d,gs,arr=targetset('target','full')
    red=setup(d,gs,arr,cc=1.25)
    s=primary(dat);sx=primary(red,window_floor=.02)
    start=time.time()
    dr=COOL/key;dr.mkdir(exist_ok=True)
    for k in range(0,len(g),256):
        dest=dr/f'{k:06}.parquet'
        batch=g.iloc[k:k+256]
        if dest.exists():
            assert np.array_equal(pd.read_parquet(dest).i,batch.i);continue
        east,north=xy(batch,tr.t_yr.to_numpy())
        rho=np.hypot(east,north)[:,idx]
        angle=np.degrees(np.arctan2(east,north))[:,idx]
        rows=[]
        for j,row in enumerate(batch.itertuples()):
            r,pa=rho[j],angle[j]
            pos=pa-2.5
            base=direction(s,r,pos)
            weak=direction(sx,r,pos)
            direct=direction(s,r,pa)
            ratio=10**(-.4*row.dg); dim=10**(-.4*row.weak_dg)
            captured={'data':direct,'pedestal':base,'weaker':weak}
            # Paired positive and inverted injections at the exact same angle.
            # No subsampling by Sobol index, which can bias position coverage.
            rng=np.random.default_rng(POP[key][3]+int(row.i))
            for tag,frame,val,case,random in [('plus',dat,ratio,'base',None),
                 ('minus',dat,-ratio,'base',None),('faint',red,dim,'color',rng)]:
                fit=inject(frame,s,r,pos+2.5,val,case,random)
                captured[tag]=direction(fit,r,pos)
            out={'i':row.i}
            for tag,values in captured.items():
                for name,val in zip(['z','e','l','flux'],values):out[tag+'_'+name]=val
            rows.append(out)
        table=pd.DataFrame(rows)
        assert np.isfinite(table).all().all()
        tmp=dest.with_suffix('.tmp');table.to_parquet(tmp,index=False,compression='zstd');tmp.replace(dest)
        if k%2048==0:print(key,k+len(batch),len(g),round(time.time()-start,1),flush=True)
    hits=pd.concat([pd.read_parquet(x)for x in sorted(dr.glob('*.parquet'))],ignore_index=True)
    assert np.array_equal(hits.i,g.i)
    hits.to_parquet(COOL/f'response_{key}.parquet',index=False,compression='zstd')
    print('done',key,len(hits),hits.data_z.max(),flush=True)
if __name__=='__main__':
    COOL.mkdir(exist_ok=True,parents=True)
    STAT.mkdir(exist_ok=True,parents=True)
    for label in sys.argv[1:]or POP:
        if not (COOL/f'{label}.parquet').exists():solve(label)
        rerun(label)
