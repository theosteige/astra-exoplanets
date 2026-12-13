"""Radial velocities for HIP 8152. Duplicate publications and pipeline variants never count as new epochs."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize,minimize_scalar,least_squares
from scipy.linalg import cho_factor,cho_solve,solve_triangular
from scipy import stats
from functools import lru_cache
import sys,json
R=Path('results')
OUT=R/'hip8152'
RV=Path('data/rv')
FR={'b':(10.751143,1393.080052),'c':(19.60517,1398.300838),'L':(40.753401,4275.915580),'s':(5.839278,1387.2577)}
ORIG={'b':(10.7511248,3973.354682),'c':(19.6050966,3986.17995),'L':(40.75389187,4275.91807),'s':(5.83932,3985.743)}
LIT={'b':(10.751014,1393.0855),'c':(19.60550,1398.2917),'L':FR['L'],'s':FR['s']}
def assemble(tell=False):
    t=pd.read_parquet(RV/'tks20.parquet').query("TKS=='HIP8152'").dropna(subset=['RVel','e_RVel']).sort_values('BJD')
    x=pd.read_parquet(RV/'tks16.parquet').query("Name=='HIP 8152'").sort_values('BJD')
    assert len(t)==len(x)==94
    assert max(abs(t.BJD.values-x.BJD.values))<.00001 and max(abs(t.RVel.values-x.RVel.values))<.0051
    choice='POSTDRS_TELL_CORR_A' if tell else 'POSTDRS_A'
    v=pd.read_csv('ref/dace_hip8152.csv')
    v=v[v.source_product_file_ext==choice].sort_values('rjd')
    y=pd.read_csv('ref/jy_espresso_dace.csv').sort_values('bjd')
    assert len(v)==26 and v.drs_qc.all() and v.rjd.is_unique
    assert max(abs(v.rjd.values+2400000-y.bjd.values))<1.e-7
    if not tell:assert max(abs(v.rv.values-y.rv_ms.values))<1.e-7
    k=pd.DataFrame(dict(inst='HIRES',t=t.BJD.values-2457000.,rv=t.RVel.values,err=t.e_RVel.values,shk=x.SHK.values,eshk=x.e_SHK.values,shk20=t.SHK.values,date=t.Date.str[:10].values,origin=t.recno.values))
    e=pd.DataFrame(dict(inst='ESPRESSO',t=v.rjd.values-57000,rv=v.rv.values,err=v.rv_err.values,shk=v.spectro_smw.values,eshk=v.spectro_smw_err.values,ha=v.spectro_halpha.values,eha=v.spectro_halpha_err.values,bis=v.ccf_bispan.values,ebis=v.ccf_bispan_err.values,fwhm=v.ccf_fwhm.values,efwhm=v.ccf_fwhm_err.values,date=v.date_night.astype(str).str[:10].values,origin=v.spectrum_id.values))
    a=pd.concat([k,e],ignore_index=True).sort_values('t')
    a['zero']=a.groupby('inst').rv.transform('median')
    a['y']=a.rv-a.zero
    a['year']=np.floor((a.t-23)/365.25).astype(int)+2015
    a['season']=np.where(a.inst=='HIRES','K','V')+a.year.astype(str)
    a['I']=(a.inst=='ESPRESSO').astype(int)
    assert a.t.is_unique and len(a)==120
    a.to_csv(OUT/('rv_tell.csv' if tell else 'rv.csv'),index=False)
    return a
def data(tell=False):
    p=OUT/('rv_tell.csv' if tell else 'rv.csv')
    return pd.read_csv(p) if p.exists() else assemble(tell)
def rvwave(t,p,tc,e=0.,w=0.):
    # Stellar RV, positive receding. t_c is inferior conjunction for i=90 degrees.
    if e<1e-8:return -np.sin((2*np.pi/p)*(t-tc))
    nu=np.pi/2.-w
    E0=2*np.arctan2(np.sqrt(1-e)*np.sin(nu/2),np.sqrt(1+e)*np.cos(nu/2))
    M=((t-tc)*(2*np.pi/p)+E0-e*np.sin(E0)+np.pi)%(2*np.pi)-np.pi
    E=M+0.85*e*np.sign(np.sin(M))
    for i in range(6 if e>.55 else 4):
        E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    f=(np.cos(E)-e)*np.cos(w)-np.sqrt(1.-e*e)*np.sin(E)*np.sin(w)
    return f/(1-e*np.cos(E))+e*np.cos(w)
def build(a,planets='bcL',extras=(),frame=FR):
    t=a.t.to_numpy()
    info={}
    for inst in a.inst.unique():info[inst]=(a.inst==inst).to_numpy().astype(float)
    for name in planets:info[name]=rvwave(t,*frame[name])
    for name in extras:
        if name=='trend':info[name]=(t-t.mean())/365.25
        elif name=='curv':info[name]=((t-t.mean())/365.25)**2
        elif name=='phase':info[name]=np.cos(2*np.pi*(t-frame['L'][1])/frame['L'][0])
        elif name=='split':info[name]=info['L']*(a.inst=='ESPRESSO').to_numpy()
        elif name=='seasons':
            for k in a.inst.unique():
                labs=sorted(a[a.inst==k].season.unique())
                for j in labs[1:]:info[j]=(a.season==j).to_numpy().astype(float)
        elif name in ('shk','shk20','ha','bis','fwhm'):
            for k in a.inst.unique():
                m=(a.inst==k).to_numpy()
                u=a[name].to_numpy();v=u[m&np.isfinite(u)]
                if len(v)<6:continue
                z=(u-np.nanmedian(v))/np.nanstd(v)
                info[name+'_'+k]=np.where(m&np.isfinite(z),z,0.)
        elif name[0]=='P':
            p=float(name[1:]);info['sin'+name]=np.sin(2*np.pi*t/p);info['cos'+name]=np.cos(2*np.pi*t/p)
        elif name[0]=='e':
            p,tc=frame[name[1:]]
            info[name+'1']=np.cos(4*np.pi*(t-tc)/p)-2*np.cos(2*np.pi*(t-tc)/p)
            info[name+'2']=np.sin(4*np.pi*(t-tc)/p)
        else:raise ValueError(name)
    return np.column_stack(list(info.values())),list(info)
def lin(x,y,w):
    a=x.T*w
    cov=np.linalg.inv(a@x)
    b=cov@(a@y)
    return b,cov,y-x@b
def profile(x,y,err,inst,jit=None):
    labels,i=np.unique(inst,return_inverse=True)
    s=err**2
    def solve(logj,full=False):
        v=s+np.exp(2.*logj[i])
        w=1./v
        b,c,r=lin(x,y,w)
        nll=.5*(np.dot(r*r,w)+np.sum(np.log(v*2*np.pi)))
        if full:
            loglike=-.5*(r*r*w+np.log(v*2*np.pi))
            return b,c,r,w,loglike
        grad=np.bincount(i,weights=(1.-r*r*w)*w*(v-s))
        return nll,grad
    if jit is None:
        init=np.log(np.array([2.7 if k=='HIRES' else 1.3 for k in labels]))
        res=minimize(solve,init,jac=True,method='L-BFGS-B',bounds=[(-6.,4.)]*len(labels))
        jj=res.x
    else:jj=np.log([jit[j] for j in labels])
    b,c,r,w,l=solve(jj,True)
    return b,c,r,w,l,dict(zip(labels,np.exp(jj)))
def fit(a,planets='bcL',extras=(),frame=FR,add=None,jit=None):
    x,n=build(a,planets,extras,frame)
    if add:
        x=np.column_stack([x,*add.values()]);n+=list(add)
    y=a.y.to_numpy()
    b,c,r,w,l,j=profile(x,y,a.err.to_numpy(),a.inst.to_numpy(),jit)
    pars=len(n)+len(j)
    stats=dict(n=len(a),params=pars,ll=l.sum(),BIC=np.log(len(a))*pars-2*l.sum(),rms=np.mean(r*r)**.5)
    stats.update({'j_'+k:v for k,v in j.items()})
    stats.update({k:v for k,v in zip(n,b)})
    stats.update({'se_'+k:v for k,v in zip(n,np.sqrt(np.diag(c)))})
    return stats,dict(x=x,b=b,c=c,r=r,w=w,l=l,j=j,n=n,y=y)
def statsrow(a,planets='bcL',extras=(),frame=FR,case='',base=None,**kw):
    if base is None:base=planets.replace('L','')
    other=[x for x in extras if x not in ('phase','split')]
    f1,_=fit(a,planets,extras,frame,**kw)
    f0,_=fit(a,base,other,frame,**kw)
    return dict(case=case or ('+'.join([planets,*extras])),deltaLL=f1['ll']-f0['ll'],deltaBIC=f0['BIC']-f1['BIC'],**f1)
def mass(K,p,m=.838,e=0.):
    return K/28.4329*(p/365.25)**(1/3)*m**(2/3)*np.sqrt(1-e*e)*317.8284
def main():
    a=assemble();at=assemble(True)
    tests=[]
    for planets in ['bcL','bcLs']:
        tests.append(statsrow(a,planets))
        for v,s in [('HIRES','K'),('ESPRESSO','V')]:
            tests.append(statsrow(a[a.inst==v],planets,case=planets+'_'+s))
        tests.append(statsrow(a,planets,frame=ORIG,case=planets+'_discovery'))
        tests.append(statsrow(a,planets,frame=LIT,case=planets+'_lit'))
        tests.append(statsrow(at,planets,case=planets+'_tell'))
        for ex in [('trend',),('trend','curv'),('seasons',),('shk',),('shk20','ha','bis','fwhm'),('shk','ha','bis','fwhm'),('eb','ec'),('P26',),('P122',),('P365.25',),('phase',),('split',)]:tests.append(statsrow(a,planets,ex))
    q=pd.DataFrame(tests)
    q.to_csv(OUT/'rv_models.csv',index=False)
    print(q[['case','n','b','c','L','se_L','s','se_s','deltaLL','deltaBIC','j_HIRES','j_ESPRESSO']].iloc[:21].round(3).to_string(index=False))
    z=[]
    for planets in ['bcL','bcLs']:
        for k in ['season','inst','year']:
            for g in a[k].unique():
                z.append(statsrow(a[a[k]!=g],planets,case=planets+' minus '+str(g)))
        for i in range(len(a)):
            z.append(statsrow(a.drop(i),planets,case=planets+f' omit {i}'))
    z=pd.DataFrame(z);z.to_csv(OUT/'rv_jack.csv',index=False)
    print(z[z.case.str.contains('minus')][['case','n','L','se_L','deltaLL','deltaBIC']].round(3).to_string(index=False))
    print('single-point L range',z[z.case.str.contains('omit')].L.agg(['min','max']))
if __name__=='__main__':main()
