"""HD 14412 nightly velocities using the published table alone."""
from hd14412_rv import *
from hd14412_arch import D
import gzip,io
from scipy.optimize import minimize
def read(hd='14412'):
    with gzip.open(D/'harada_2025.mrt.gz','rt')as f:
        a=[l for l in f if l[:7].strip()==hd]
    columns=['hd','bjd','v','err','shk','eshk','ha','eha','EW','eEW','rhk','erhk','bis','fwhm','ins','ref']
    q=pd.read_fwf(io.StringIO(''.join(a)),colspecs=[(0,7),(8,22),(23,33),(34,41),(42,49),(50,57),(58,65),(66,73),(74,84),(85,95),(96,103),(104,111),(112,125),(126,137),(138,149),(150,169)],names=columns)
    q['t']=q.bjd-2457000.;q['night']=np.floor(q.t).astype(int)
    for k in ['shk','ha','rhk','EW','bis','fwhm']:q.loc[q[k].isin([-1.,0.]),k]=np.nan
    return q.sort_values('t').reset_index(drop=True)
def nights(d):
    b=[]
    for (i,n),v in d.groupby(['ins','night']):
        w=1./v.err.values**2
        row=dict(ins=i,night=n,n=len(v),err=1./np.sqrt(w.sum()))
        for c in ('t','v','shk','ha','rhk','EW','bis','fwhm'):
            idx=v[c].notna().to_numpy()
            row[c]=np.average(v[c].to_numpy()[idx],weights=w[idx])if idx.sum()else np.nan
        b.append(row)
    return pd.DataFrame(b).sort_values('t').reset_index(drop=True)
def get():
    d=read()
    d.to_csv(HOME/'rv_published.csv',index=False)
    df=nights(d[(d.err>0)&(d.err<50)&d.v.notna()])
    df.to_csv(HOME/'rv_published_nights.csv',index=False)
    print('n',len(d),len(df),d.err.min(),d.err.max(),flush=True)
    print(df.groupby('ins').agg({'n':['sum','count'],'t':['min','max'],'v':['min','max','median','std'],'err':'median','shk':'count','ha':'count'}).round(2).to_string())
    return df
if __name__=='__main__':
    x=get()
    compare({k:v for k,v in x.groupby('ins')if len(v)>10})
