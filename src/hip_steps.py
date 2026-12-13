"""Sensitivity to detector motion, common-mode and gaps, for primary and phase scan.
No templates fit through the data gaps. Anchor ephemeris taken from original clean fit.
"""
from hip_alias import *
from hip_other import P
def step_cases(sec,tc,ref,field='PDCSAP_FLUX',rate='native',span=.62,omit=False):
    if rate=='native':h=native(sec)
    else:
        with np.load(P/f's{sec:04d}_fast.npz') as z:h={k:z[k].astype(float) if k!='QUALITY' else z[k] for k in z.files}
    t=h['TIME'];q=h['QUALITY'];f=h[field]
    m=valid(q,sec,'scattered' if field=='SAP_FLUX' and rate=='native' else 'clean')
    m&=(abs(t-tc)<span)&~others(t)&np.isfinite(t+f)&(f>0)
    if omit:m&=abs(delta(t,ref.period,ref.epoch))>.17
    if (abs(t[m]-tc)<.125).sum()<16 or (abs(t[m]-tc)>.165).sum()<24:return [],[]
    x=t[m]-tc;flux=f[m].astype(float);err=h[field+'_ERR'][m]
    y=(flux/np.median(flux[abs(x)>.165])-1.)*1.e6
    keep=abs(y-np.median(y))<max(7.*mad(y),6.e3)
    m[np.where(m)[0][~keep]]=False
    x=x[keep];y=y[keep];err=err[keep];cad=h['CADENCENO'][m]
    H=-transit(x,ref.period,ref.k,ref.b,ref.durh/24.,exp=1./(720 if rate=='native' else 4320))/(ref.k**2*1e6)
    pos=[];bkg=h['SAP_BKG'][m]
    for key in ['POS_CORR1','POS_CORR2','SAP_BKG','MOM_CENTR1','MOM_CENTR2']:
        a=h[key][m];n=np.isfinite(a)
        if n.sum()>8:
            z=np.interp(x,x[n],a[n]);z=(z-np.median(z))/max(np.std(z),.00001)
            pos.append(z)
        else:pos.append(x*0.)
    X=np.column_stack([np.ones(len(x)),x])
    p=np.column_stack(pos)
    results=[];records=[]
    choices={'linear':X,'curve':np.c_[X,x*x],'pos':np.c_[X,p[:,:2]],'bkg':np.c_[X,p[:,2]],'pos_bkg':np.c_[X,p[:,:3]],'moment':np.c_[X,p[:,3:]],'all_diag':np.c_[X,x*x,p]}
    for gap in [.04,.10]:
        groups=np.cumsum(np.r_[0,np.diff(x)>gap])
        J=np.column_stack([X]+[(groups==i).astype(float) for i in range(1,1+groups.max())])
        choices[f'jump{gap}']=J
        choices[f'jump{gap}_pos']=np.c_[J,p[:,:2]]
        choices[f'jump{gap}_slope']=np.c_[J,J[:,2:]*x[:,None]]
        if gap==.04:
            for i in range(1,groups.max()+1):
                j=np.where(groups==i)[0][0]
                records.append(dict(sec=sec,time=tc,tprev=x[j-1]*24.,tnext=x[j]*24.,length=(x[j]-x[j-1])*24.,field=field,rate=rate,dx=h['POS_CORR1'][m][j]-h['POS_CORR1'][m][j-1],dy=h['POS_CORR2'][m][j]-h['POS_CORR2'][m][j-1]))
    for case,A in choices.items():
        info=np.linalg.norm(project(H,A))/np.linalg.norm(project(H,X))
        if info<.02:continue
        dep,s,cl,noise=compare(x,H,y,A)
        nominal=np.linalg.norm(project(H,A)*(err*1.e6/np.median(flux)))/np.sum(project(H,A)**2)
        cl=max(cl,nominal)
        results.append(dict(sec=sec,time=tc,field=field,rate=rate,case=case,span=span,depth=dep,err=cl,z=dep/cl,info=info,n=len(x),ninside=(H>.4).sum()))
    return results,records
def main():
    results=[];gaps=[]
    v=loadref();w=pd.read_csv(OUT/'secondary.csv').query('ref==0')
    phase=w.loc[w.z.idxmax()].phase
    for s in [30,97,107,108]:
        t=v.epoch+round((MID[s]-v.epoch)/v.period)*v.period
        for rate in ['native','fast'] if s!=30 else ['native']:
            for f in ['PDCSAP_FLUX','SAP_FLUX']:
                for span in [.38,.5,.62,.8,.95]:
                    rows,g=step_cases(s,t,v,f,rate,span)
                    results.extend([dict(test='primary',**x) for x in rows])
                    if span==.62:gaps.extend([dict(test='primary',**x) for x in g])
    for win in windows(v,v.period,phase):
        for rate in ['native','fast'] if win['sec']>30 else ['native']:
            for f in ['PDCSAP_FLUX','SAP_FLUX']:
                rows,g=step_cases(win['sec'],win['tc'],v,f,rate,.62,True)
                results.extend([dict(test='secondary_max',**x) for x in rows])
                gaps.extend([dict(test='secondary_max',**x) for x in g])
    a=pd.DataFrame(results);a.to_csv(OUT/'systematics_variants.csv',index=False)
    pd.DataFrame(gaps).to_csv(OUT/'systematics_gaps.csv',index=False)
    v=a[(a.span==.62)&(a.rate=='native')&((a.field=='PDCSAP_FLUX')|((a.sec==97)&(a.test=='primary')))]
    print(v.pivot(index=['test','sec','time'],columns='case',values='depth').round(1).to_string())
    print(v.pivot(index=['test','sec','time'],columns='case',values='z').round(1).to_string())
    u=a[(a.test=='secondary_max')&(a.rate=='native')&(a.field=='PDCSAP_FLUX')].copy()
    mat=[]
    for k,z in u.groupby('case'):
        c=combine(z)
        c2=combine(z[z.sec!=108])
        mat.append(dict(case=k,depth=c['depth'],err=c['err'],z=c['z'],z_non108=c2['z'],maxz=c['maxz'],n=c['n'],heterogeneity=c['chi2_depth']))
    pd.DataFrame(mat).to_csv(OUT/'secondary_peak.csv',index=False)
if __name__=='__main__':main()
