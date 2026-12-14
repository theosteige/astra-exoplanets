"""Retrospective K2 C5 roll challenge. All inputs previously spent in discovery."""
from pathlib import Path
import io,gzip,json,sys,csv
import numpy as np
import pandas as pd
from imaged_access import authorize,read,emit,save,sha,PLAN,RESULTS,A,D
from imaged_events import local_fit
from imaged_kernel import template,CAD,phase,mad
from search import series

ROOT=RESULTS/'roll'
EPIC='211510580'
P,E,DUR=5.31471,2310.1306,.079
SPIKE=2310.449
POINT=2334.89807
TRIAL=70.037536
SPAN=.19298755
PDC='ec19cc780d0065e543732ee0f90f7d26f6eabae8456410293d29c360546df281'


def load():
    k=A/'pdc'/f'{EPIC}_c5.npz'
    m=json.loads(k.with_suffix('.json').read_bytes())
    assert str(m['epic'])==EPIC and m['camp']==5 and m['npz']==PDC
    assert m['lock']==sha((D/'pdc.json').read_bytes())
    assert len([v for v in csv.DictReader((D/'pdc_inputs.csv').open())if v['sha256']==m['sha256']and v['epic']==EPIC and v['code']=='5'])==1
    b=k.read_bytes();assert sha(b)==PDC
    with np.load(io.BytesIO(b))as f:
        data={key:f[key].astype(float)for key in f.files}
    return data,m


def cohort():
    q=read(D/'inputs.csv')
    s=read(D/'sample.csv')
    x=q[(q.code==5)&(q.rows_withheld==0)].merge(s[['epic','ra','dec','mag','train']],on='epic',validate='one_to_one')
    assert len(x)==2531 and x.train.apply(lambda a:'5'in str(a).split()).all()
    star=x.loc[x.epic==EPIC].iloc[0]
    x['sep']=np.hypot((x.ra-star.ra)*np.cos(star.dec*np.pi/180.),x.dec-star.dec)
    return x.sort_values('sep')


def sff(row):
    path=A/'train'/f'{row.epic}_c5.txt.gz'
    raw=gzip.decompress(path.read_bytes())
    assert sha(raw)==row.sha256
    return series(raw)


def signed_check(t,y,c,d):
    sel=abs(t-c)<max(5.*d,.5)
    q=local_fit(t[sel],y[sel],CAD,c,d,1000.,1,[])
    return {k:q.get(k,np.nan)for k in ('core','area','gap_cad','linear_snr','quad_snr','quad_depth','quad_worst','quad_sigma')}


def compare():
    x=cohort()
    out=[]
    for row in x.itertuples():
        record=dict(epic=row.epic,sep=row.sep,mag=row.mag,sha256=row.sha256)
        arr=sff(row)
        for name,c,d in [('main',POINT,SPAN),('spike',SPIKE,.056)]:
            if arr is None:v={}
            else:v=signed_check(*arr,c,d)
            out.append(dict(**record,event=name,**v))
    table=pd.DataFrame(out)
    emit(ROOT/'fields.csv.gz',table)
    for event in ('main','spike'):
        z=table[(table.event==event)&table.quad_snr.notna()]
        print(event,len(z),[round(v,2)for v in z.quad_snr.quantile([.05,.50,.95])],
              'depth z>3 / z<-3',sum(z.quad_snr>3),sum(z.quad_snr<-3),flush=True)
        for radius in (.5,1.,2.):
            a=z[(z.epic!=EPIC)&(z.sep<radius)]
            print('near',radius,len(a),round(a.quad_snr.median(),2),sum(a.quad_snr>3),sum(a.quad_snr<-3),flush=True)


def transfer(raw,span,step):
    # Out-of-window local linear surface in pointing and time. Time scale and
    # spatial scales are selected independent of the in-window flux.
    t,x,y,z,pdc,q=[raw[f]for f in ('TIME','POS_CORR1','POS_CORR2','SAP_FLUX','PDCSAP_FLUX','SAP_QUALITY')]
    use=np.isfinite(t+x+y+z+pdc)&(q==0)
    t,x,y,z,pdc=[a[use]for a in (t,x,y,z,pdc)]
    u=(x-y)/np.sqrt(2.);v=(x+y)/np.sqrt(2.)
    masked=(abs(phase(t,P,E))<.095)|(abs(t-POINT)<.23)|(abs(t-SPIKE)<.13)
    pri=np.log(z)
    pred=[];counts=[];rms=[];near=[]
    for i in range(len(t)):
        a=(u-u[i])/step
        b=(v-v[i])/(step*.22)
        c=(t-t[i])/span
        dist=np.sqrt(a*a+b*b+c*c)
        use=(dist<3.)&~masked&(abs(t-t[i])>.26)
        sel=np.flatnonzero(use)
        near.append(np.sum((np.hypot(x-x[i],y-y[i])<.016)&~masked&(abs(t-t[i])>.26)&(abs(t-t[i])<5.)))
        if len(sel)<12:
            pred.append(np.nan);counts.append(len(sel));rms.append(np.nan);continue
        ur,vr,tr=a[sel],b[sel],c[sel]
        weights=np.exp(-.5*dist[sel]**2)
        design=np.column_stack((np.ones(len(sel)),ur,vr,tr,ur**2,ur*vr,ur*tr,tr**2))
        w=weights.copy()
        for k in range(3):
            h=design.T*w
            norm=h@design+np.diag([1e-8,.001,.001,.001,.01,.01,.01,.01])
            coef=np.linalg.solve(norm,h@pri[sel])
            resid=pri[sel]-design@coef
            sigma=max(mad(resid),.0001)
            w=weights*np.minimum(1.,2.5*sigma/np.maximum(abs(resid),1.e-10))
        pred.append(coef[0]);counts.append(w.sum()**2/(w@w));rms.append(sigma)
    df=pd.DataFrame(dict(t=t,x=x,y=y,sap=z,pdc=pdc,sap_resid=(np.exp(pri-np.array(pred))-1.)*1.e6,
                      n_eff=counts,neighbors=near,scatter=np.array(rms)*1.e6,span=span,step=step))
    return df


def challenge(digest):
    authorize(digest)
    data,m=load()
    # Include every valid long-cadence sample in the local summary, including
    # the known single and the two most prominent SFF features.
    targets=[('main',POINT,SPAN),('spike',SPIKE,.056)]
    targets+=[('inner',E+k*P,DUR)for k in range(-3,14)if 2307.<E+k*P<2381.]
    summary=[];windows=[]
    for span,step in [(2.,.045),(3.5,.031),(6.,.022)]:
        x=transfer(data,span,step)
        good=x.sap_resid.notna()
        print('Window',span,step,'usable',sum(good),flush=True)
        for case,c,d in targets:
            rr=x[abs(x.t-c)<max(2*d,.25)].copy()
            if case!='inner':
                rr['event']=case;windows.append(rr)
            for mode in ('pdc','sap','sap_resid'):
                if mode!='sap_resid'and span!=2.:continue
                col=x[mode].to_numpy()
                if mode!='sap_resid':col=1e6*(col/np.median(col)-1.)
                ok=np.isfinite(col)
                q=signed_check(x.t.to_numpy()[ok],col[ok],c,d)
                summary.append(dict(case=case,c=c,d=d,span=span,step=step,mode=mode,**q))
    x=cohort()
    arr=sff(next(x.itertuples()))
    for case,c,d in targets:
        summary.append(dict(case=case,c=c,d=d,span=0.,step=0.,mode='SFF',**signed_check(*arr,c,d)))
    y=pd.DataFrame(summary)
    emit(ROOT/'fits.csv',y)
    emit(ROOT/'windows.csv.gz',pd.concat(windows,ignore_index=True))
    save(ROOT/'PDC.json',m)
    print(y[y.case=='main'][['mode','span','quad_depth','quad_sigma','quad_snr','linear_snr']].round(2).to_string(index=False),flush=True)
    print('Inner controls',y[y.case=='inner'].groupby(['mode','span'])[['quad_depth','quad_snr']].median().round(2),flush=True)
    compare()


if __name__=='__main__':challenge(sys.argv[1])
