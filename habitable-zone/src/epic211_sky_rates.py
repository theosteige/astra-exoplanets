"""Joint detection accounting for one orbit per binary across all imaging data.

Use intersection for cross-model recovery and union across experiments on
the very same trajectory. No application of detector marginal sensitivities
as statistically independent probabilities. The native TRICERATOPS results
are kept separate from these alternative physical prior calculations.
"""
from epic211_joint import *
from functools import lru_cache
W=V/'integrated'
SM=IM/'sky_mapper'
RAW=CACHE.parent/'sm'
COOL=CACHE/'cool'
F=V/'faint'
RANGE={'ultra':(.075,.1,20),'normal':(.1,M,80)}
def check():
    assert sha(SM/'frozen.sha256')=='8e8eb214e2ca66ec99615ddf4f2464b96e37f9e03eaa61166061fc50d547fbf7'
    for l in (SM/'frozen.sha256').read_text().splitlines():
        h,n=l.split(maxsplit=1);assert sha(SM/n)==h,n
    for mode in ('full','simple','wide'):
        t=pd.read_csv(SM/f'target_{mode}.csv')
        u=pd.read_csv(SM/f'null_{mode}.csv')
        assert len(t)==2 and t.n.min()>=25 and u.sid.nunique()==258
        assert not t.passed15.any()
        if mode=='full':
            assert not t.passed.any()
            assert max(u.groupby('sign').passed15.mean())<.05
def imaged(key):
    check()
    t=pd.read_parquet(COOL/f'{key}.parquet')
    r=pd.read_parquet(COOL/f'response_{key}.parquet')
    assert np.array_equal(t.i[t.measure],r.i)
    t=t.join(r.set_index('i'),on='i',validate='1:1')
    t['blend_p']=t.p
    m=(t.maximum>=350.)&(t.minimum<=1900.)
    sm={}
    for mode in ('full','simple'):
        u=pd.read_parquet(RAW/f'tracks_{key}_{mode}.parquet')
        assert np.array_equal(t.i[m],u.i)
        good=(u.rmin>=350.)&(u.rmax<=1900.)
        for k in ['hard','hard18','hard12','pair']:
            temp=np.zeros(len(t),bool)
            temp[u.i.values]=(good&u[k]).to_numpy()
            sm[mode+'_'+k]=temp
    def both(k):return sm['full_'+k]&sm['simple_'+k]
    def afpass(tag,h=45.,scale=1.):
        def value(v):
            delta=t[tag+'_'+v]-t[('weaker_' if tag=='faint'else 'pedestal_')+v]
            return delta*scale*(-1 if tag=='minus'else 1)
        return ((value('z')>=h)&(value('e')>=5.)&(value('l')>=5.)&(t.data_z.abs()<h)).to_numpy()
    def paired(h=45.,scale=1.):return afpass('plus',h,scale)&afpass('minus',h,scale)&afpass('faint',h,scale)
    c1,c2=bound_cfht()
    def cfht(c=c1,offset=.35):return limit(t.cfht.to_numpy(),c)>=t.weak_dg.to_numpy()+offset
    ast=t.minimum_dc.to_numpy()>=36.
    af=paired();cf=cfht();sky=both('hard')
    out=t.cfht.to_numpy()>15000.
    def stay(a=ast,g=af,c=cf,s=sky,past=0.,m=0.,fi=0.,fg=0.,fs=0.):
        # Assign correlated failure allowances, crediting only the strongest
        # available constraint where two or more tests detect the same orbit.
        z=np.ones(len(t))
        for test,loss in [(g,max(fg,fi)),(s,max(fs,fi)),(c,fi),(a,m),(out,past)]:
            z=np.minimum(z,np.where(test,loss,1.))
        return z
    prioronly=stay(s=False)
    tests=dict(strict=stay(),before=prioronly,half=stay(g=paired(scale=.5),s=both('hard18')),
              simple=stay(s=sm['simple_hard']),full=stay(s=sm['full_hard']),pair=stay(s=both('pair')),
              hard18=stay(s=both('hard18')),hard12=stay(s=both('hard12')),
              relaxed=stay(g=paired(30.),s=both('hard12')),old=stay(c=cfht(c2)),color=stay(c=cfht(offset=1.)),
              noaf=stay(g=False),nocfht=stay(c=False),noastro=stay(a=False),noimages=stay(g=False,c=False,s=False),
              highfloor=stay(m=.01,fi=.01),outer01=stay(past=.01),outside=stay(past=1.),nothing=np.ones(len(t)))
    for label,f in [('005',.005),('01',.01),('02',.02),('05',.05),('08',2/26),('12',3/26),('20',.20)]:
        tests['imaging'+label]=stay(fi=f)
        tests['window'+label]=stay(fg=f,fs=f)
        tests['sm'+label]=stay(fs=f)
        tests['every'+label]=stay(m=f,fi=f)
    flags=pd.DataFrame(dict(i=t.i,ast=ast,af=af,sm=sky,cfht=cf,out=out,pre=prioronly,post=tests['strict']))
    assert np.array_equal(tests['strict'],prioronly*(~sky))
    return t,flags,tests
@lru_cache(None)
def sed_table():
    return pd.read_csv(TOP/'sed211/results/lr_vs_q_all_variants.csv').pivot(index='q',columns='variant',values='lr')
def likelihood(q,model='conservative'):
    d=sed_table()
    sel=d[d.index>=.28]
    def curve(s):return np.interp(q,sel.index,s,left=1.)
    c=curve(sel.conservative)
    if model=='off':return np.ones_like(q)
    if model=='maximum':return curve(sel.max(axis=1))
    if model=='floor':return np.maximum(.1,c)
    if model=='sqrt':return np.sqrt(c)
    if model=='nir':return curve(sel.spec_plus_NIR_only)
    return curve(sel[model])
def condition(t,key,flags,tests):
    lo,hi,n=RANGE[key]
    edges=np.linspace(lo,hi,n+1)
    j=np.searchsorted(edges,t.m2.to_numpy(),side='right')-1
    cnt=np.bincount(j,minlength=n)
    assert np.min(cnt)>=1400
    def binavg(v):return np.bincount(j,weights=np.array(v,dtype=float),minlength=n)/cnt
    w=prior(t)
    st=tests['strict']
    check=pd.read_csv(F/f'{key}_grid.csv')
    np.testing.assert_allclose(binavg(w*tests['before']),check.strict,rtol=1.e-10)
    table=dict(lo=edges[:-1],hi=edges[1:],n=cnt,sm=binavg(flags.sm),removed=binavg(flags.pre-flags.post),
               missed=binavg(st))
    rates={k:binavg(w*v)for k,v in tests.items()}
    for k,kw in [('stable',{'close':'stable'}),('smooth',{'close':'smooth'}),('all',{'close':'all'}),
            ('molusc',{'close':'molusc'}),('pericenter',{'close':'pericenter'}),('thermal',{'ecc':'thermal'}),
            ('beta',{'ecc':'beta'}),('low',{'ecc':'low'}),('pkg',{'how':'package'})]:
        weight=prior(t,**kw)
        rates[k]=binavg(weight*st)
        if k in ('all','stable','molusc','smooth'):rates[k+'_im05']=binavg(weight*tests['imaging05'])
    z=t.a.to_numpy()
    relax=np.interp(np.log10(z),[0.,1.,np.log10(200.)],[0.,.15,1.])
    for a0 in (10.,20.):
        sig=1.16
        wt=.268/(sig*np.sqrt(2*np.pi))*np.exp(-.5*((np.log10(z)-np.log10(a0))/sig)**2)*np.log10(4500/.15)
        rates['winters%d'%a0]=binavg(wt*st*relax)
    q=t.q.to_numpy()
    v=qpdf(q)*(hi-lo)/(M-.10)
    table.update(rates)
    o=pd.DataFrame(table)
    o.to_csv(W/f'{key}_rates.csv',index=False,float_format='%.14g')
    flags.to_parquet(W/f'{key}_flags.parquet',compression='zstd',index=False)
    rows=[]
    for name,f in tests.items():
        rows.append(dict(key=key,test=name,frequency=np.mean(v*w*f),frequency_sed=np.mean(v*w*f*likelihood(q)),
            excluded=int((f<1.).sum()),n=len(t)))
    qa=pd.DataFrame(rows)
    qa.to_csv(W/f'{key}_global.csv',index=False,float_format='%.14g')
    print(key,'n',len(t),'SM',flags.sm.sum(),'unique',int(sum(flags.pre-flags.post)),flush=True)
    print(qa.iloc[:8].round(7).to_string(index=False),flush=True)
    return o
def main():
    W.mkdir(exist_ok=True,parents=True)
    for key in RANGE:
        t,g,d=imaged(key)
        condition(t,key,g,d)
if __name__=='__main__':main()
