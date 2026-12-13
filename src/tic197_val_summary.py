"""Combine repeated scenario integrations, retaining original and restricted cases.
Excluding a source based on the images is conditional. No product of image
scores and TRICERATOPS probabilities is used. No model for instrumental risk.
"""
from pathlib import Path
from scipy.special import logsumexp,softmax
import numpy as np,pandas as pd
D=Path('results/tic197591675/validation')
A,B=197591675,197591673
def fields(d,keep,correction):
    p=d.lnZ_pool.to_numpy().copy()
    if correction:p+=np.log(d.f_ratio)
    p[~keep]=-np.inf
    w=softmax(p)
    def f(q):return np.sum(w[np.asarray(q)])
    neb=d.scenario.str.contains('EB')
    pc=d.scenario.isin(['TP','PTP','DTP'])
    fromB=d.ID.eq(B)&d.scenario.eq('NTP')
    return dict(FPP=f(~pc),NFPP=f(d.index>=15),B_planet=f(fromB),
        EB=f(neb),EB_A=f(neb&d.ID.eq(A)),EB_B=f(neb&d.ID.eq(B)),EB_far=f(neb&~d.ID.isin([A,B])),
        STP=f(d.scenario.eq('STP')),BTP=f(d.scenario.eq('BTP')),outside_A_B_planet=f(~(pc|fromB)),
        logsum=float(logsumexp(p)))
def group(prefix):
    stars=pd.read_csv(D/(prefix+'_stars.csv')).set_index('ID')
    samples=[]
    for file in sorted(D.glob(prefix+'_[0-9]*.csv')):
        d=pd.read_csv(file)
        assert d.ID.iloc[0]==A and d.ID.iloc[15]==B
        d.lnZ=d.lnZ.fillna(-np.inf)
        if not np.allclose(softmax(d.lnZ.to_numpy()),d.prob,rtol=1e-6,atol=1.e-11):raise ValueError(file)
        assert abs(d.FPP.iloc[0]-1.+d.prob.iloc[[0,3,9]].sum())<1.e-6
        if samples:assert d[['ID','scenario']].equals(samples[0][['ID','scenario']])
        samples.append(d)
    if not samples:return None,None
    l=np.stack([d.lnZ for d in samples])
    M=len(l)
    df=samples[0][['ID','scenario']].copy()
    df['f_ratio']=stars.fluxratio.loc[A]/df.ID.map(stars.fluxratio)
    df['lnZ_pool']=logsumexp(l,axis=0)-np.log(M)
    df['prob_pool']=softmax(df.lnZ_pool.to_numpy())
    df['prob_samescale']=softmax((df.lnZ_pool+np.log(df.f_ratio)).to_numpy())
    df['method']=prefix
    df['repeats']=M
    rows=[]
    for scope,keep in [('all',df.ID>0),('AB',df.ID.isin([A,B])),('A',df.ID.eq(A))]:
        for norm in ['package','samescale']:
            corr=norm=='samescale'
            z=fields(df,keep,corr)
            row=dict(method=prefix,stars=scope,normalization=norm,repeats=M,**z)
            a=np.stack([d.prob.to_numpy() for d in samples])
            if corr:a*=df.f_ratio.to_numpy()[None,:]
            a[:,~keep]=0.
            a/=a.sum(1)[:,None]
            # Spread over runs, not population or systematic error.
            for name,k in [('FPP',~df.scenario.isin(['TP','PTP','DTP'])),('EB',df.scenario.str.contains('EB'))]:
                x=a[:,k].sum(1)
                for j,h in zip(['min','med','max'],[np.min,np.median,np.max]):row[name+'_'+j]=h(x)
            rows.append(row)
    return df,pd.DataFrame(rows)
def main():
    z=[];p=[]
    for f in sorted(D.glob('*_stars.csv')):
        w,q=group(f.name[:-10])
        if q is None:continue
        z.append(q);p.append(w)
    v=pd.concat(z,ignore_index=True);ps=pd.concat(p,ignore_index=True)
    v.to_csv(D/'summary.csv',index=False);ps.to_csv(D/'pooled.csv',index=False)
    print(v[((v.stars=='all')&(v.normalization=='package'))|v.method.eq('main_emp_1_1000000_9')][['method','stars','normalization','repeats','FPP','NFPP','B_planet','EB','STP','EB_far','outside_A_B_planet']].round(6).to_string(index=False))
if __name__=='__main__':main()
