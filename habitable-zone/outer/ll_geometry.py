"""Simple cadence planning model. Nominal mission windows only and no target epochs."""
from ll_plan import *
from nv_roster import hz
from scipy.special import erf
def model():
    # Two active spans per sector. Windows are generic planning approximations.
    windows=[[0.,27.],[733.],[1466.]]
    d=json.loads((L/'lhs.json').read_bytes());star=d['catalogues'][1]['matched'][0]
    R,M,T=[num(star[k])for k in ['st_rad','st_mass','st_teff']]
    a,b,c,d=hz(R,M,T);grid=(np.arange(192)+.5)/192.;phi=(np.arange(512)+.5)/512.
    periods=a*(d/a)**grid
    result=[]
    for p in periods:
        visits=[]
        for group in windows:
            idx=np.arange(int(min(group)//p)-2,int((max(group)+27.)//p)+2)
            time=p*(idx[None,:]+phi[:,None]);good=np.zeros_like(time,dtype=bool)
            for off in group:
                dt=time-off
                good|=((dt>=.8)&(dt<=12.4))|((dt>=14.3)&(dt<=26.3))
            visits.append((idx,good))
        j,A=visits[0];N=A.sum(axis=1);nbar=A@j/np.maximum(1,N)
        X=np.sum(A*(j-nbar[:,None])**2,axis=1)
        span=np.max(np.where(A,j,-1000),axis=1)-np.min(np.where(A,j,1000),axis=1)
        covered=(N>=3)&(span*p>=.8*p*2.)
        H=.8*1.8149*R*(p/M)**(1./3.)
        row=dict(period=p,duration=H,pD3=np.mean(covered))
        both=covered.copy()
        for m,(cycles,mask)in enumerate(visits[1:],1):
            n=mask.sum(axis=1);seen=(n>=1);both&=seen
            K=np.sum(mask*cycles,axis=1)/np.maximum(1,n)
            z=np.sqrt(1/np.maximum(1,N)+(K-nbar)**2/np.maximum(X,1.e-8))
            use=covered&seen
            row['pT'+str(m)]=np.mean(seen)
            for sigma0 in [2,5,10]:
                sig=z*sigma0/60.
                tag=str(m)+'_'+str(sigma0)
                row['Pmiss'+tag]=np.mean(np.where(use,1.-erf(.5*H/np.maximum(1.e-9,sig)/np.sqrt(2.)),0.))
                row['Pcycle'+tag]=np.mean(use&(3.*sig>.25*p*24.))
                row['Pcoverage'+tag]=np.mean(use)
        row['both']=np.mean(both);result.append(row)
    return result
def summarize(q):
    mean=lambda k:np.mean([num(r[k])for r in q]);result=dict(D3=mean('pD3'),T1=mean('pT1'),T2=mean('pT2'),covered_all=mean('both'))
    for t in [1,2]:
        for sig in [2,5,10]:
            tag=str(t)+'_'+str(sig)
            result['outside_half_duration_'+tag]=mean('Pmiss'+tag)/mean('Pcoverage'+tag)
            result['ambiguous_cycle_'+tag]=mean('Pcycle'+tag)/mean('Pcoverage'+tag)
    return result
if __name__=='__main__':
    confirm();q=model();write(L/'window.csv',q);z=summarize(q);jwrite(L/'geometry.json',z);print({k:round(float(v),4)for k,v in z.items()})
