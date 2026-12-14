"""Post-selection diagnostics of one failed JR peak, NO forecast or new observations."""
from jr_diagnostics import *
import erfa
from itertools import product
CODES='e3f00a8291458583d0fade7af790a63bd041c131eb8922aaf431a0327f3a2890 8cb2de4af802e17199f0783dd9d72d102721444812359bcbffc6da5ecf6dc485'.split()
D=Path("jrdiag")
S=1.0027379093;Y=365.2568983;MOON=29.530588853;P=14.952007274918133;F=1/P
def source():
    x=load_disc(*CODES);old=pull_old();origin=old['GJ4274']
    assert len(origin.t)==60 and len(x.t)==57
    pk=estimate(make(x,'plain'),P);assert abs(pk['Q']-5.241705744206536)<1e-7
    rows=[json.loads(z)for z in gzip.decompress(Path('spirou/headers.jsonl.gz').read_bytes()).splitlines()]
    idx={r['key']:r for r in read('spirou/allocation.csv.gz')if r['decision']=='D'}
    assert len(rows)==len(idx)==2407
    return x,pk,old,rows,idx
def change(a,extra=None,outcome=None):
    y=a.y if outcome is None else outcome
    A=a.A if extra is None else np.column_stack((a.A,a.W@extra))
    M=np.eye(len(y))-A@np.linalg.pinv(A)
    return SimpleNamespace(**dict(vars(a),y=y,A=A,M=M,P=M@a.W,r=M@a.W@y,dof=len(y)-np.linalg.matrix_rank(A)))
def amplitude(a,period=P):
    q=estimate(a,period)
    return {k:q[k]for k in ('amp','err','Q','phase','dof')}
def stress(a,pk,kind,columns=None):
    m=a if columns is None else change(a,columns)
    return dict(kind=kind,n=a.n,**amplitude(m),**transfer(m,pk))
def joint(a,pk,p,tag):
    q=estimate(a,P);alt=estimate(a,p)
    Y0=trig(a.t,P);Y1=trig(a.t,p)
    u,v=[np.linalg.qr(a.P@i)[0]for i in (Y0,Y1)]
    rho=np.linalg.svd(u.T@v,compute_uv=False)
    A=change(a,Y1);B=change(a,Y0)
    # Positive means a better residual likelihood for P, equal numbers of parameters.
    deviance=a.n*np.log((A.r@A.r)/(B.r@B.r))
    return dict(mode=a.mode,n=a.n,alt=tag,p=p,window_minus=abs(np.exp(2j*np.pi*(1/p-F)*a.t).mean()),window_plus=abs(np.exp(2j*np.pi*(1/p+F)*a.t).mean()),rhigh=rho[0],rlow=rho[1],q_base=q['Q'],q_alt=alt['Q'],d_deviance=deviance,q_base_after=estimate(A,P)['Q'],q_alt_after=estimate(B,p)['Q'],**transfer(A,pk))
def geometric(x):
    # Approximate geocentric positions at BJD_TDB (~minutes from arrival) using local SOFA routines only.
    # This compares phase and geometry, not scattered sunlight levels in fibers.
    t=x.t;u=erfa.moon98(t,0.)['p'];v=-erfa.epv00(t,0.)[0]['p']
    u/=np.linalg.norm(u,axis=1)[:,None];v/=np.linalg.norm(v,axis=1)[:,None]
    r=next(z for z in read(J/'stars.csv')if z['hostname']==HOST);dir=erfa.s2c(np.deg2rad(num(r['ra'])),np.deg2rad(num(r['dec'])))
    cos_el=np.sum(u*v,axis=1);cross=np.cross(v,u)@np.array([0.,-np.sin(.409093),np.cos(.409093)])
    phase=np.arctan2(cross,cos_el)
    fraction=.5*(1-cos_el);dist=np.rad2deg(np.arccos(u@dir))
    return {'moon_cos':np.cos(phase),'moon_sin':np.sin(phase),'moon2_cos':np.cos(phase*2),'moon2_sin':np.sin(phase*2),'moon_light':fraction,'moon_separation':dist,'moon_light_over_angle':fraction/np.maximum(1.-u@dir,.02)}
def assemble(x,old):
    raw=old['GJ4274'];ids={n:i for i,n in enumerate(raw.night)};r=[ids[q]for q in x.night]
    v={k:raw.act[r,j]for j,k in enumerate(sp_reduce.PROXIES)}
    v.update({k:getattr(x,k)for k in ('v1','v2','v3','temp','bl','berv','err')})
    v.update(geometric(x));v['bl_abs']=abs(x.bl);v['temp_abs']=abs(x.temp)
    v['BERV2']=scale(v['BERV'])**2;v['BERV3']=scale(v['BERV'])**3
    v['BERV_H2O']=scale(v['BERV'])*scale(v['TLPEH2O']);return v
def proxies(x,pk,v):
    out=[]
    for k,y in v.items():
        m=np.isfinite(y)
        if m.sum()<20 or np.nanstd(y)<1.e-13:continue
        s=slice_frame(x,m);a=make(s,'plain')
        q=make(SimpleNamespace(**dict(vars(s),y=scale(y[m]),err=np.ones(len(s.t)))),'plain')
        # Same nuisance set as the plain peak. Also report raw periodicity without known clocks.
        r=change(a,scale(y[m]));w=transfer(q,pk)
        periods=np.r_[np.arange(4.555,4.6151,.0005),2.285,2.3];Q=power(q,paired_basis(q,periods))
        out.append(dict(sensor=k,n=int(m.sum()),lo=min(y[m]),hi=max(y[m]),**amplitude(q),**w,rot_Q=max(Q),best_rot=periods[Q.argmax()],corr=np.corrcoef(a.r,q.r)[0,1],conditional_Q=estimate(r,P)['Q'],conditional_z=transfer(r,pk)['z']))
    return out
def action(x,pk,v):
    sets={'telluric':'BERV TLPEH2O AIRMASS','telluric_nonlinear':'BERV BERV2 BERV3 TLPEH2O AIRMASS BERV_H2O','drifts':'RV_DRIFT WFPDRIFT','shape':'CCFMFWHM CCFMCONT CCFMBISV','snr':'err SPEMSNR CCFSNRST','temp':'temp temp_abs','magnetic':'bl bl_abs temp temp_abs','moon':'moon_cos moon_sin moon2_cos moon2_sin','scattered':'moon_light_over_angle moon_separation','combined':'TLPEH2O AIRMASS BERV BERV2 BERV3 RV_DRIFT CCFMFWHM CCFMBISV SPEMSNR bl temp moon_cos moon_sin moon2_cos moon2_sin'}
    out=[]
    for mode in ('plain','wapiti'):
        a=make(x,mode);out.append(stress(a,pk,mode+'_base'))
        for name,keys in sets.items():
            f=[scale(v[z])for z in keys.split()]
            if 'bl'in keys.split():f.append((~np.isfinite(x.bl)).astype(float))
            out.append(stress(a,pk,mode+'_'+name,np.column_stack(f)))
        for rot in (4.57,4.60):
            rot_terms=np.column_stack([trig(x.t,rot/h)for h in (1,2,3)])
            out.append(stress(a,pk,mode+'_spin3_'+str(rot),rot_terms))
            out.append(stress(a,pk,mode+'_season_spin_'+str(rot),np.column_stack([trig(x.t,rot)*(x.season==r)[:,None]for r in np.unique(x.season)])))
        # Eccentricity or phase/period uncertainty of the known planets, fitted as nuisance terms.
        for label,terms in [('ecc',np.column_stack([trig(x.t,p/2)for p in KNOWN])),('phase_drift',np.column_stack([trig(x.t,p)*scale(x.t)[:,None]for p in KNOWN])),('season_bc',np.column_stack([trig(x.t,p)*(x.season==s)[:,None]for p in KNOWN for s in (1,2)]))]:
            out.append(stress(a,pk,mode+'_'+label,terms))
        # Reject highest geometric contamination fraction or greatest deviations from median.
        for k in ('moon_light','moon_light_over_angle','AIRMASS','TLPEH2O','bl','temp','RV_DRIFT'):
            w=abs(v[k]-np.nanmedian(v[k]))if k in ('bl','temp','RV_DRIFT')else v[k]
            m=w<=np.nanquantile(w,.8)
            out.append(stress(make(slice_frame(x,m),mode),pk,mode+'_remove_high_'+k))
        for label,mask in [('no2020',x.season>0),('no2022',x.season!=1),('only2023',x.season==2),('magnetic_available',np.isfinite(x.bl))]:
            out.append(stress(make(slice_frame(x,mask),mode),pk,mode+'_'+label))
    return out
def apero_stress(x,pk,rows,idx):
    out=[]
    for pipe in sp_reduce.PIPELINES:
        m,bad=sp_reduce.series(rows,idx,'GJ4274',pipe)
        for label,w in [('all',np.ones(len(m.t),bool)),('overlap',np.isin(m.night,x.night))]:
            sub=sp_reduce.subset(m,w);y=SimpleNamespace(t=sub.t,y=sub.y,err=sub.err,night=sub.night,berv=sub.act[:,0],water=sub.act[:,1])
            a=make(y,'apero');out.append(stress(a,pk,pipe+'_'+label))
    return out
def comparing(x,pk,old):
    o=old['GJ4274'];s=SimpleNamespace(t=o.t,y=o.y,err=o.err,night=o.night,berv=o.act[:,0],water=o.act[:,1])
    options={'lunar':MOON,'lunar2':MOON/2,'lunar_sid2':27.321661/2,'earth':Y,'earth24':Y/24,'earth25':Y/25,'15d':15.,'twice':2*P,'half':P/2,'spin':4.57,'spinwide':4.60,'19d_TCE':19.1544}
    for n,q in enumerate([14.578729281773347,14.426355983404289,14.791774143831738]):options['shoulder'+str(n)]=q
    for name,freq in [('day',1.),('sid',S),('sid2',2*S),('year',1/Y),('month',1/MOON)]:
        for k in (-1,1):options[name+str(k)]=1/abs(freq+k*F)
    models=[make(x,k)for k in ('plain','wapiti','magnetic')]+[make(s,'apero')]
    models.extend(make(slice_frame(x,x.season==2),k)for k in ('plain','wapiti'))
    return [joint(a,pk,p,tag)for a in models for tag,p in options.items()]
def write_new(file,rows):
    # Portable text precision. No modification of the original discovery bundle.
    v=[{k:(format(val,'.10g')if isinstance(val,(float,np.floating))else str(val))for k,val in q.items()}for q in rows]
    exact(D/(file+'.csv'),v)
def main():
    D.mkdir(exist_ok=True);x,pk,old,r,idx=source();v=assemble(x,old)
    for key,res in [('proxy',proxies(x,pk,v)),('covariate',action(x,pk,v)),('reductions',apero_stress(x,pk,r,idx)),('comparisons',comparing(x,pk,old))]:
        write_new(key,res);print(key,len(res))
if __name__=='__main__':main()
