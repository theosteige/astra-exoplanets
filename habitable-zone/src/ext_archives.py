"""Independent archive predictions, using only the unchanged K2 posterior."""
from ext_forecast import TOP,PAPER,PRED,PLAN,SEAL,OFFSETS,verify,posterior,predict,emit,now,save,file_sha
import json,sys
import pandas as pd,numpy as np
from pathlib import Path
from scipy.special import logsumexp
from scipy.stats import norm
from mixed_review import shape
ARCH=PAPER/'other'
SRC=Path('external_pixels')/'other'
GID='3623596635563322112'
RA,DEC=199.67311737220714,-10.367396820388777
LOCK=ARCH/'forecast.json'
DIGEST=LOCK.with_suffix('.sha256')
def mass_k(mstar,companion_me,days):
    return (2*np.pi*6.67430e-11/(86400*days))**(1./3.)*companion_me*5.9722e24/(mstar*1.98847e30+companion_me*5.9722e24)**(2./3.)
def ledger():
    verify()
    assert not SRC.exists()and not LOCK.exists()and not DIGEST.exists()
    z=posterior()
    v=[]
    for j in range(-1200,501):
        tc=predict(z,j)+2457000.
        v.append([j,*np.quantile(tc,[.025,.16,.50,.84,.975])])
    tab=ARCH/'transits.csv'
    pd.DataFrame(v,columns=['cycle','bjd025','bjd16','bjd50','bjd84','bjd975']).to_csv(tab,index=False,float_format='%.9f')
    files=[PLAN,SEAL,*OFFSETS.values(),ARCH/'protocol.md',tab,Path(__file__).resolve(),TOP/'src/mixed_review.py',
           PAPER/'tess/result.json',PAPER/'stellar_sensitivity.json',ARCH/'cheops.json']
    mass=[1.,3.,10.,317.83,13*317.83,75*317.83,100*317.83]
    data=dict(epic=212609826,tic=178927572,source=GID,epoch=2017.5,ra=RA,dec=DEC,utc=now(),
        forecast='K2 only, epoch_bkjd + 2454833 + j * period_d in BJD_TDB, correlated draws',
        critical_k_mps=[dict(stellar_mass=m,earth_mass=x,semi_amplitude=mass_k(m,x,np.median(z[1])))for m in [.17,.185,.20]for x in mass],
        times=np.quantile(z[0]+2457000.,[.025,.5,.975]).tolist(),period=np.quantile(z[1],[.025,.5,.975]).tolist(),
        sha256={p.relative_to(TOP).as_posix():file_sha(p)for p in files})
    save(LOCK,emit(data));save(DIGEST,(file_sha(LOCK)+'  '+LOCK.name+'\n').encode())
    print(data['utc'],file_sha(LOCK),v[0],v[-1])
def check():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    verify()
    assert file_sha(LOCK)==DIGEST.read_text().split()[0]
    info=json.loads(LOCK.read_bytes())
    for key,h in info['sha256'].items():assert file_sha(TOP/key)==h,key
    assert info['source']==GID and info['ra']==RA and info['dec']==DEC
    return info
def template(t,ex,shift=0.,kind='all',joint=False):
    # t in BTJD at exposure centre. Far phases are exactly zero.
    z=posterior(kind)
    t=np.asarray(t)-shift
    exp=np.broadcast_to(np.asarray(ex),len(t))
    j=np.rint((t-np.median(z[0]))/np.median(z[1])).astype(int)
    assert (j>=-1200).all()and (j<=500).all()
    out=np.zeros((len(t),len(z.T)))if joint else np.zeros(len(t))
    base=t-np.median(z[0])-np.median(z[1])*j
    indices=np.flatnonzero(abs(base)<.5+.00018*abs(j))
    for start in range(0,len(indices),128):
        k=indices[start:start+128]
        x=(t[k,None]-z[0]-z[1]*j[k,None])/z[2]
        s=shape(x,np.maximum(.000001,exp[k,None])/z[2],z[3])*z[4]
        out[k]=s if joint else s.mean(axis=1)
    return j,out
def radial(t,kind='all'):
    z=posterior(kind)
    # Receding velocities positive. A circular orbit crosses zero downward.
    return -np.sin(2*np.pi*((np.asarray(t)[:,None]-z[0])/z[1]))
def rv_test(t,rv,sigma):
    ref=radial(t).mean(axis=1);w=1/np.square(sigma)
    x=ref-np.average(ref,weights=w)
    y=rv-np.average(rv,weights=w)
    info=w@(x*x)
    if len(t)<3 or info<=0:return dict(n=len(t),available=False)
    k=(w@(x*y))/info
    chi=w@np.square(y-k*x)/max(1,len(rv)-2)
    error=np.sqrt(max(1.,chi)/info)
    top=max(0.,k)+norm.ppf(.9973)*error
    return dict(n=len(t),available=True,semi_amplitude=k,error=error,z=k/error,chi=chi,upper_screen=top)
if __name__=='__main__':
    if sys.argv[1]=='freeze':ledger()
    elif sys.argv[1]=='verify':print(check()['utc'],file_sha(LOCK))
