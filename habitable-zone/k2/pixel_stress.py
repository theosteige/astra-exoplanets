"""Independent aperture extraction on C6 target pixels, with roll and rotation regressors.
This is a same-photon discovery stress test. It cannot validate an origin on the target.
"""
from stellar_stress import *
from check_products import records
from astropy.io import fits
def roll_fit(t,f,x,y,c,prot,v):
 # Regress against principal roll, its cross-track residual and stellar harmonics
 # on neighboring cadences. Hold all five candidate windows out of the regression.
 n=abs(t-c)<4.5
 extrapolate=abs(t-c)<.26
 good=n&(abs(phase(t,v['period'],v['first']))>.16)
 idx=np.where(n)[0]
 X=np.column_stack((x[n],y[n]));X=X-np.median(X,axis=0)
 X=X@np.linalg.eigh(X[good[n]].T@X[good[n]])[1];X/=np.maximum(np.std(X[good[n]],axis=0),.001)
 a,b=X.T
 H=np.column_stack((design(t[n],c,prot,5),a,b,a*b,a*a,b*b,b**3,b**4,(t[n]-c)*b))
 weights=(1.-((t[n]-c)/4.5)**2)**2*good[n]
 w=weights.copy()
 for _ in range(6):
  coeff=np.linalg.lstsq(np.sqrt(w[:,None])*H,np.sqrt(w)*f[n],rcond=None)[0]
  r=f[n]-H@coeff;s=mad(r[good[n]])
  w=weights/(1.+(r/(3.5*s))**4)
 return r[extrapolate[n]],s
def extract():
 v=trial();q=v['period'];e=v['first'];d=v['duration']
 root=A/'checks'/str(E)
 meta=json.loads((root/'tpf_6.fits.gz.json').read_bytes())if(root/'tpf_6.fits.gz.json').exists()else None
 a,b,data=records(E,6,'tpf')
 assert a['CHANNEL']==77 and a['CAMPAIGN']==6 and b['BJDREFI']==2454833
 with fits.open(root/'tpf_6.fits.gz',memmap=False)as h:
  mask=h[2].data.copy();hdr=h[2].header
 xx,yy=np.meshgrid(np.arange(mask.shape[1]),np.arange(mask.shape[0]))
 r=np.sqrt((xx+1.-hdr['CRPIX1'])**2+(yy+1.-hdr['CRPIX2'])**2)
 aps={'pipeline':(mask&2)>0}
 for rad in [1.67,2.35,3.35]:aps[str(rad)]=(mask>0)&(r<rad)
 ok=(data['QUALITY']&1130799)==0
 for name in ['TIME','POS_CORR1','POS_CORR2']:ok&=np.isfinite(data[name])
 ok&=np.isfinite(data['FLUX'][:,aps['3.35']]).all(axis=1)
 t,x,y=[data[n][ok].astype(float)for n in ['TIME','POS_CORR1','POS_CORR2']]
 table=np.loadtxt('tmp/ensemble/c6.csv',delimiter=',',skiprows=1)
 info=[];rows=[];events=[]
 tag,c,tt,f,_=next(input_data(E));prot=rotate(tt,f,v)
 for j in range(5):
  mid=e+j*q;the=abs(t-mid)<.030
  for i in np.where(the)[0]:
   ens=table[np.argmin(abs(table[:,0]-t[i]))];s=data[ok][i]
   info.append(dict(cycle=j,tc=mid,t=t[i],delta_h=(t[i]-mid)*24.,quality=s['QUALITY'],x=x[i],y=y[i],dx=x[i]-x[i-1],dy=y[i]-y[i-1],
    bkg=float(np.nanmedian(s['FLUX_BKG'])),nr=int(np.sum(np.nan_to_num(s['COSMIC_RAYS'])>0)),
    ensemble_sep=abs(ens[0]-t[i]),ensemble_n=ens[1],ensemble_median=ens[2],frac_dip3=ens[4],frac_rise3=ens[5]))
 for name,ap in aps.items():
  z=data['FLUX'][ok][:,ap].astype(float).sum(1);med=np.median(z);f=(z/med-1.)*1.e6
  sigma=np.median(np.sqrt(np.square(data['FLUX_ERR'][ok][:,ap].astype(float)).sum(1)))/med*1.e6
  curves={True:[],False:[]}
  for j in range(5):
   mid=e+j*q;u=t[abs(t-mid)<.26]
   r,s=roll_fit(t,f,x,y,mid,prot,v)
   for cut in curves:
    keep=r<3.5*s if cut else np.ones_like(r,dtype=bool)
    L=win(u[keep],r[keep],max(s,sigma),mid,d)
    if L:L.j=j;L.frac=j/4.;L.camp=6;curves[cut].append(L)
  for cut,L in curves.items():
   b,ev=stats(L,v);rows.append(dict(aperture=name,n_pix=ap.sum(),medianFlux=med,err=sigma,clip=cut,**b))
   events.extend(dict(aperture=name,clip=cut,**a)for a in ev)
   print(name,cut,len(ev),round(b['depth']),round(b['z'],2),[round(a['z'],2)for a in ev],flush=True)
 save(PATH/'pixel_summary.csv',rows);save(PATH/'pixel_events.csv',events);save(PATH/'detector.csv',info)
if __name__=='__main__':extract()
