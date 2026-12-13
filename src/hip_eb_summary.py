"""Local odds ratios at selected P for diluted dwarf eclipses vs one planet.
Weights omit the occurrence of both systems and any external imaging/velocities.
"""
from hip_host_summary import *
EB=ALT/'eclipses'
def ebdata(f):
    info=json.loads(f.read_text())
    df=pd.read_parquet(f.with_suffix('.parquet'))
    assert abs(logsumexp(df.logwt)-info['logZ'])<1.e-6
    assert info['offset']==-16315.
    assert np.all(df.light.between(.0005,.5))
    df['q']=df.m2/df.m1
    df['extent']=df.b/(1.+df.k)
    df['duration_offset']=1440.*df.dt
    df['edge']=df.b-abs(1.-df.k)
    df['maxloglik']=df.logL-np.log(df.pr)
    df['primaryflux']=df.f*df.light
    df['secondaryflux']=(1.-df.f)*df.light
    return info,df
def compare(model='main'):
    planet=[json.loads(x.read_text())for x in sorted(HOST.glob(f'{model}_single_*.json'))]
    assert len(planet)>0
    assert all(v['offset']==-16315. for v in planet)
    norm={k:logsumexp([v[k]for v in planet])-np.log(len(planet))for k in ['broken','flat']}
    runs=[];states=[];combined=[]
    opt=[]
    for branch in ['primary','occult','paircirc','flipcirc','pair','flip','primarycirc','occultcirc']:
        items=[]
        for f in sorted(EB.glob(f'{model}_{branch}_*.json')):
            info,d=ebdata(f)
            for lim in [.5,.10,.05,.01,.005,.002,.001]:
                ok=d.light<=lim
                lognorm=np.log(np.log(lim/.0005)/np.log(.50/.0005))
                sub=d.loc[ok].copy()
                if not len(sub):continue
                L,n,maxweight=stats(sub.logwt.to_numpy()-lognorm)
                runs.append({**info,'cut':lim,'lnZlim':L,'ess':n,'maxwt':maxweight,
                            'lnR':L-norm['broken'],'mode':sub.maxloglik.max(),
                            'meanlight':softmax(sub.logwt.to_numpy())@sub.light.to_numpy()})
            items.append(d)
            opt.append({**d.loc[d.maxloglik.idxmax()].to_dict(),**info})
        if not items:continue
        d=pd.concat(items,ignore_index=True)
        table=pd.DataFrame(runs)
        z=table[table.branch==branch]
        for lim,sub in z.groupby('cut'):
            ok=d.light<=lim
            v=d.loc[ok]
            L,n,maxweight=stats(v.logwt.to_numpy()-np.log(len(items))-np.log(np.log(lim/.0005)/np.log(.50/.0005)))
            assert abs(L-logsumexp(sub.lnZlim)+np.log(len(items)))<1.e-4
            w=softmax(v.logwt.to_numpy())
            combined.append(dict(sample=model,branch=branch,cut=lim,n_runs=len(items),lnZ=L,ess=n,maxwt=maxweight,
                min_ess=sub.ess.min(),scatter=sub.lnZlim.std(),spread=sub.lnZlim.max()-sub.lnZlim.min(),
                z_planet=norm['broken'],z_planet_flat=norm['flat'],lnR=L-norm['broken'],ratio=np.exp(L-norm['broken']),
                lnRflat=L-norm['flat'],ratio_flat=np.exp(L-norm['flat']),maxloglik=sub['mode'].max(),
                graze=w[v.edge>0.].sum(),q95=w[v.q>.95].sum(),e6=w[v.e>.6].sum(),light05=w[v.light<.005].sum()))
            for name in ['P','epoch','m1','m2','b','q','k','light','primaryflux','secondaryflux','e','extent','duration_offset','edge']:
                lo,x,hi=wquant(v[name].to_numpy(),w)
                states.append(dict(sample=model,branch=branch,cut=lim,param=name,lower=lo,median=x,upper=hi))
    a=pd.DataFrame(combined)
    for k,v in [('runs',runs),('estimates',states),('models',combined),('peaks',opt)]:
        pd.DataFrame(v).to_csv(ALT/f'eb_{model}_{k}.csv',index=False)
    print('planet',norm)
    print(a[a.cut==.5][['branch','n_runs','lnZ','ess','scatter','lnR','ratio','lnRflat','maxloglik','graze','q95','e6','light05']].round(6).to_string(index=False))
    print(a.pivot(index='branch',columns='cut',values='lnR').round(2))
    return a
if __name__=='__main__':compare()
