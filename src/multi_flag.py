"""Score all the pre-indexed flagged intervals."""
from multi_hold import *
def template(x,d,dt):
    return trapezoid((x[:,None]+np.linspace(-.48,.48,11)*dt)/d).mean(axis=1)
def estimate(x,f,s,g,dep=0.,deg=1,more=None,red='reference',factor=1.):
    a=basis(x,deg)
    if more is not None:a=np.column_stack([a,more])
    w=g<.001
    y0=np.median(f[w])
    y=(f/y0-1.)*1.e6/factor;err=(s/y0)*1.e6/factor
    u=w[:-1]&w[1:]&(np.diff(x)<1.5*np.median(np.diff(x)))
    wn=robust(np.diff(y)[u])/np.sqrt(2.)
    if not wn>0.:return {},None,None,None
    err*=max(.85,wn/np.median(err))
    out,res=fixed(x,y,a,err,g,ref=dep,red=red,out=True)
    return out,res,y,err
def analyze(r,mode='sap',deg=1,span=.5,red='reference',savefile=True):
    h=header(r.tic,r.sec);f=dict(np.load(cache(r.tic,r.sec)))
    src='SAP_FLUX'if mode=='sap'else'PDCSAP_FLUX'
    x=f['TIME']-r.tc;q=f['QUALITY']
    ok=(abs(x)<max(span,2.7*r.d))&(q&~(128|4096|16384|32768)==0)
    y=f[src].astype(float);s=f[src+'_ERR'].astype(float)
    ok&=np.isfinite(x+y+s)&(y>0)&(s>0)
    a=dict(**r._asdict(),mode=mode,deg=deg,span=span,red=red,nb=ok.sum(),inside=np.sum(ok&(abs(x)<.5*r.d)))
    if a['nb']<70 or a['inside']<9:return a
    x=x[ok];y=y[ok];s=s[ok]
    g=template(x,r.d,h['TIMEDEL'])
    factor=h['CROWDSAP']if mode=='sap'else 1.
    out,res,raw,err=estimate(x,y,s,g,dep=r.depth,deg=deg,red=red,factor=factor)
    a.update({('fit'if k=='depth'else k):v for k,v in out.items()})
    a['left']=np.sum(x<-.73*r.d);a['right']=np.sum(x>.73*r.d)
    if savefile and res is not None:
        pd.DataFrame(dict(x=x,y=raw,flux=res,err=err,g=g,flag=q[ok],bg=f['SAP_BKG'][ok],
          dx=f['POS_CORR1'][ok],dy=f['POS_CORR2'][ok])).to_csv(D/f'flag_{r.tic}_{r.sec}_{r.n}_{mode}.csv',index=False)
    return a
def run():
    df=checked().query('ok<.35*exp and avail>0')
    out=[]
    for r in df.itertuples(index=False):
        for k in ['sap','pdc']:
            for order,span,red in [(1,.5,'reference'),(2,.5,'reference'),(1,.3,'reference'),(1,.5,'broad')]:
                out.append(analyze(r,k,order,span,red,order==1 and span==.5 and red=='reference'))
    z=pd.DataFrame(out);z.to_csv(D/'flag_results.csv',index=False)
    print(z.query('mode=="sap" and deg==1 and span==.5 and red=="reference"')['tic sec n tc depth nb inside left right fit lo hi white delta'.split()].round(2).to_string(index=False))
    print(z[z['mode']=='sap'].groupby(['tic','deg','span','red']).delta.sum(min_count=1).round(3))
if __name__=='__main__':run()

