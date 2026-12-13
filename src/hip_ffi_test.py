"""Apply a fixed SPOC ephemeris to full frame image extractions outside the primary analysis."""
from hip_qlp import Q
from hip_check_controls import *
def run():
    ref=loadref()
    a=pd.read_csv(OUT/'first_native_fits.csv')
    vb=a.query("label=='b'").iloc[0]
    rows=[]
    for p in sorted(Q.glob('*/*.fits')):
        with fits.open(p) as z:
            h=z[1].data;sec=int(z[0].header['SECTOR'])
            assert z[1].header['TIMESYS']=='TDB' and z[1].header['BJDREFI']==2457000
            t=h['TIME'].astype(float);q=h['QUALITY'];tc=ref.epoch+round((MID[sec]-ref.epoch)/ref.period)*ref.period
            exp=np.nanmedian(np.diff(t))
            for field in [x for x in h.names if 'FLUX' in x and not 'ERR' in x and 'BKG' not in x]:
                flux=h[field].astype(float)
                for policy in ['clean','finite']:
                    for degree in ([1,2] if sec!=3 else [1]):
                        m=(abs(t-tc)<.62)&np.isfinite(flux+t)&(flux>0)&((q==0) if policy=='clean' else True)
                        if sec==3:m&=(t>=1382.04)&(t<1382.535)
                        else:m&=~others(t)
                        x=t[m]-tc
                        if min((abs(x)<.12).sum(),(abs(x)>.16).sum())<5:continue
                        y=(flux[m]/np.nanmedian(flux[m][abs(x)>.16])-1.)*1e6
                        H=-transit(x,ref.period,ref.k,ref.b,ref.durh/24.,exp=exp,n=15)/(ref.k**2*1e6)
                        X=np.column_stack([x**j for j in range(degree+1)])
                        if sec==3:
                            B=-transit(t[m]-vb.epoch+vb.period,vb.period,vb.k,vb.b,vb.durh/24.,exp=exp,n=15)/(vb.k**2*1e6)
                            X=np.c_[X,B]
                        # Reject gross outliers, keep ingress and egress. 
                        keep=abs(y-np.median(y))<max(7.*mad(y),5000.)
                        y,H,x,X=y[keep],H[keep],x[keep],X[keep]
                        dep,s,cl,n=compare(x,H,y,X)
                        c=project(y+dep*H,X)-dep*H
                        if field in ['SAP_FLUX','DET_FLUX','KSPSAP_FLUX','SYS_RM_FLUX'] and degree==1:
                            pd.DataFrame(dict(time=x+tc,x=x,flux=y,local=c,template=H,q=q[m][keep])).to_csv(OUT/f'ffi_{p.parent.stem}_{sec}_{field}_{policy}.csv',index=False)
                        rows.append(dict(product=p.parent.stem,sec=sec,field=field,policy=policy,degree=degree,ref=tc,n=len(x),inside=(abs(x)<.12).sum(),exp=exp*86400,dep=dep,white=s,err=cl,z=dep/cl,scatter=n))
    res=pd.DataFrame(rows);res.to_csv(OUT/'ffi_cases.csv',index=False)
    print(res[(res.degree==1)&(~res.field.str.contains('SML|LAG'))].round(2).to_string(index=False))
if __name__=='__main__':run()
