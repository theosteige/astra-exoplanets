"""External orbit draws for the unmodified TRICERATOPS CSV interface.

These are importance-resampled Keplerian simulations, not output of the
MOLUSC executable.  Rate = rows after the package cut divided by package N.
This diagnostic never rescales or deletes the EB or EBx2P branches.
"""
from epic211_sky_rates import *
HERE=V/'direct'
PATHK=TOP/'image211/outputs/EPIC211904757_UKIRT_K_triceratops_conservative.csv'
def make(N=200000):
    HERE.mkdir(exist_ok=True,parents=True)
    t,flags,tests=imaged('normal')
    rows=[]
    for tag,mode,sed in [('joint','strict','conservative'),('nosed','strict','off'),
                         ('stress','half','conservative'),('loss','imaging01','conservative')]:
        weights=prior(t,close='all')*qpdf(t.q.to_numpy())*tests[mode]*likelihood(t.q.to_numpy(),sed)
        # Do not suppress tight binaries before the package applies its own cut.
        n=int(np.rint(N*weights.mean()))
        assert 0<n<N
        cdf=np.cumsum(weights)
        idx=np.searchsorted(cdf,cdf[-1]*(np.arange(n)+.5)/n)
        assert np.all(weights[idx]>0)
        sample=t.iloc[idx].copy().sample(frac=1.,random_state=772473)
        surviving=t.a*(1.-t.e)>10.
        after=int(surviving.iloc[idx].sum())
        assert after>0
        name=HERE/f'input_{tag}_{N}.csv'
        body=pd.DataFrame({'semi-major axis(AU)':sample.a,'mass ratio':sample.q,
            'eccentricity':sample.e,'orbit':sample.i}).to_csv(index=False,float_format='%.13g').encode()
        if name.exists():assert name.read_bytes()==body
        else:name.write_bytes(body)
        rows.append(dict(model=tag,N=N,rows=n,draws_after_cut=after,pre=weights.mean(),
                        post=np.mean(weights*surviving),realized=after/N,
                        input=sha(name),curve=sha(PATHK)))
    table=pd.DataFrame(rows)
    table.to_csv(HERE/f'rates_{N}.csv',index=False)
    print(table.iloc[:,:7].to_string(index=False))
if __name__=='__main__':make(int(sys.argv[1])if len(sys.argv)>1 else 200000)
