"""Conditional sensitivity of the planet-on-a-companion alternative.
Population odds examples explicitly specify a prior prevalence F. No claim
that these are representative prevalence values. No binary/false-alarm term.
"""
from pathlib import Path
import numpy as np,pandas as pd,math,json,sys
from scipy.special import softmax,logsumexp,betaln
from scipy.stats import beta
ALT=Path('results/hip8152/host_comparison')
HOST=ALT/'runs'
PROB=ALT/'companion_weights'
S0=.08/.838
def table(perm):
    v=pd.concat([pd.read_csv(p) for p in sorted(PROB.glob('weights_*.csv'))])
    if perm is not None:v=v[v.seed.isin(perm)]
    df=v.groupby(['circ','mode','method','lo','hi'],as_index=False,observed=True)[['n','k']].sum()
    assert np.all(df.n>0.)
    curves={}
    for name,g in df.groupby(['circ','mode','method']):
        g=g.sort_values('lo')
        frac=g.k.to_numpy()/g.n.to_numpy()
        curves[name]=g.lo.to_numpy(),frac
    return curves
def wquant(x,w):
    j=np.argsort(x)
    return np.interp([.16,.5,.84],(w[j].cumsum()-.5*w[j])/np.sum(w),x[j])
def stats(y):
    w=softmax(y)
    return logsumexp(y),1./(w@w),w.max()
def prep(d):
    q=d.m2.to_numpy()/.838 if 'm2'in d.columns else np.ones(len(d))*.3
    e=d.e.to_numpy()
    e0=.08
    lray=np.log(e/e0**2)-.5*(e/e0)**2-np.log1p(-np.exp(-.5/e0**2))
    lbeta=beta.logpdf(e,.867,3.03)
    y=d.logwt.to_numpy()-np.log(.6*d.dens.to_numpy()+.4)
    yb=y+np.log(d.dens.to_numpy())
    ye=yb+lray-lbeta
    warp=np.where(q>=.95,.90+.10*(1.-S0)/.05,.90)
    mod={'standard':yb,'flat':y,'lowe':ye,'twin':yb+np.log(warp) if 'm2' in d else yb}
    return q,mod
def per_run(f,curves):
    info=json.loads(f.read_text())
    d=pd.read_parquet(f.with_suffix('.parquet'))
    q,mod=prep(d)
    results=[]
    common={k:info[k] for k in ['sample','model','seed','nlive','ns','ncall','err','elapsed']}
    common['offset']=info['offset']
    assert abs(logsumexp(mod['standard'])-info['broken'])<1.e-6
    is_secondary=info['model']=='secondary'
    if info['model']=='single':curves={(False,'all','none'):([0.],[1.])}
    bins={}
    for (circ,amode,screen),(lo,val) in curves.items():
        if (circ or amode not in ['all','beyond3','beyond10','farperi'] or
            screen not in ['none','imaging','softimage','loose','strict','norv']):continue
        if len(lo) not in bins:bins[len(lo)]=np.searchsorted(lo,q,side='right')-1
        idx=bins[len(lo)]
        assert min(idx)>=0
        p=np.asarray(val)[idx]
        with np.errstate(divide='ignore'):
            add=np.log(p)
        for prior,y in mod.items():
            t=y+add
            L,ess,weight=stats(t)
            w=softmax(t)
            row=dict(**common,sep=amode,screen=screen,prior=prior,lnZ=L,ESS=ess,wmax=weight,
                q95=w[q>.95].sum(),q99=w[q>.99].sum(),graze=w[d.b+d.k>1.].sum(),
                lowF=w[d.f<.05].sum(),bright=w[d.f>.3].sum(),tailE=w[d.e>.6].sum())
            if (amode=='beyond3' or (amode=='all' and screen=='none')):
                for key in ['Rp','e','f','b','m','R','epoch','P','k']:
                    row[key+'_lo'],row[key],row[key+'_hi']=wquant(d[key].to_numpy(),w)
            results.append(row)
    return results
def collect(curves,save=True):
    a=pd.DataFrame([e for x in sorted(HOST.glob('*.json'))for e in per_run(x,curves)])
    if save:a.to_csv(ALT/'host_runs.csv',index=False)
    seen=set(a['sample']);rows=[]
    for key,z in a.groupby(['sample','prior']):
        if z.model.nunique()!=3:continue
        data={}
        for model in ['single','primary','secondary']:
            v=z[z.model==model].copy()
            data[model]=v
        for (amode,screen),secondary in data['secondary'].groupby(['sep','screen']):
            primary=data['primary']
            primary=primary[(primary.sep==amode)&(primary.screen==screen)]
            single=data['single']
            assert secondary['offset'].nunique()==1 and primary['offset'].iloc[0]==single['offset'].iloc[0]==secondary['offset'].iloc[0]
            rec=dict(sample=key[0],prior=key[1],sep=amode,screen=screen)
            for c,t in [('s',single),('p',primary),('c',secondary)]:
                # Evidence estimates are unbiased in linear space in the
                # ideal nested sampler. Summarize independent replicates.
                lz=t.lnZ.to_numpy()
                rec[c+'_lnZ']=logsumexp(lz)-np.log(len(t))
                rec[c+'_runs']=len(t)
                rec[c+'_scatter']=np.std(lz,ddof=1) if len(t)>1 else np.nan
                rec[c+'_minESS']=t.ESS.min()
            rec['ln_sec_single']=rec['c_lnZ']-rec['s_lnZ']
            rec['ln_pri_single']=rec['p_lnZ']-rec['s_lnZ']
            rec['sec_single']=np.exp(rec['ln_sec_single'])
            rec['sec_primary']=np.exp(rec['c_lnZ']-rec['p_lnZ'])
            for f in [.25,.50,.75]:
                # Pre-observation binary fraction, equal planet occurrence.
                rec['odds_'+str(int(100*f))]=f*rec['sec_single']/((1.-f)+f*np.exp(rec['ln_pri_single']))
            rows.append(rec)
    tab=pd.DataFrame(rows)
    if len(tab) and save:tab.to_csv(ALT/'host_models.csv',index=False)
    return a,tab
def main():
    c=table(None)
    a,b=collect(c)
    if len(b)==0:return
    keep=b[(b['sample']=='main')&(b.sep=='beyond3')&~b.screen.isin(['norv','softimage'])]
    show=['prior','screen','c_runs','ln_sec_single','sec_single','sec_primary','odds_50','c_minESS']
    print(keep[show].round(7).to_string(index=False))
    print(a[(a['sample']=='main')&(a.sep=='beyond3')&(a.screen=='none')&(a.prior=='standard')][['model','seed','lnZ','Rp','e','k','f','q95','graze','ESS']].round(4).to_string(index=False))
if __name__=='__main__':main()
