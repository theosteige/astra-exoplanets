"""Check published C5 epoch and short periods tied to the selected C5 feature."""
import sys,math
import numpy as np,pandas as pd
from sparse_event_search import load,inputs,save
from sparse_event_kernel import fit,shape,CAD
from recurrence_score import bank,WIDTH
from types import SimpleNamespace as NS

E=211950843
T=2309.1786911
U=2342.52


def run(digest):
    stars=load(digest)
    assert stars[E].train==(5,)
    _,fc,ss,_=inputs(E,5)
    rows=[];flux=[];hits=[]
    for tag,q in [('FCOR',fc[0]),('SFF',ss[0])]:
        _,t,f,s=q[:4]
        m=abs(t-U)<.17
        flags=q[-1][m]if tag=='FCOR'else np.full(sum(m),-1)
        for a,b,k in zip(t[m],f[m],flags):flux.append(dict(source=tag,time=a,ppm=b,flag=k))
        for tc in [T,U,2366.855594]:
            for d in [.055,.075,.10,.12848918654,.17,.225]:
                v=fit(t,f,s,tc,d,1,1,3.5)
                if v:rows.append(dict(source=tag,event=tc,d=d,**v))
        m=NS(times=np.array([t.min(),t.max()]))
        g=bank((t,f),{'all':m},0.,1.)
        from recurrence_score import STEP
        for a in [T,U]:
            p=1./np.linspace(1./40.,1./.65,27500)
            # Include exact divisors of the separation before scoring.
            p=np.r_[p,(U-T)/np.arange(1,52)]
            for j in (1,3,5,7):
                den=np.zeros(len(p));num=np.zeros(len(p))
                count=np.zeros(len(p),int);opposite=np.zeros(len(p),int)
                for i in range(-math.ceil((a-t[0])*1.55),math.ceil((t[-1]-a)*1.55)+1):
                    if not i:continue
                    tc=a+i*p
                    k=(tc>t[0])&(tc<t[-1])
                    ix=np.rint((tc[k]-g.low)/STEP).astype(int)
                    z=g.z[j,ix];w=g.inv[j,ix]
                    den[k]+=w*w;num[k]+=w*np.clip(z,-5.,5.)
                    count[k]+=(w>0.);opposite[k]+=(z< -2.)
                score=num/np.sqrt(np.maximum(1e-20,den))
                for sign in [1,-1]:
                    good=count>=2
                    idx=np.argsort(np.where(good,-sign*score,np.inf))
                    used=[]
                    for i in idx:
                        if len(used)>=4:break
                        if any(abs(v-p[i])/v<.005 for v in used):continue
                        used.append(p[i])
                        hits.append(dict(source=tag,event=a,d=WIDTH[j],sign=sign,p=p[i],z=sign*score[i],
                                     dep=sign*num[i]/den[i],n=count[i],opposite=opposite[i],kind='free'))
                for i in range(len(p)-51,len(p)-44):
                    hits.append(dict(source=tag,event=a,d=WIDTH[j],sign=1,p=p[i],z=score[i],
                                     dep=num[i]/max(1e-20,den[i]),n=count[i],opposite=opposite[i],kind='divider'))
    save('843_wings',flux);save('843_fixed',rows);save('843_residual',hits)
    x=pd.DataFrame(rows);print(x[x.event==U][['source','d','depth','error','z','chi']].round(3).to_string(index=False))
    print(pd.DataFrame(flux).round(2).head(17).to_string(index=False))
    z=pd.DataFrame(hits).sort_values('z',ascending=False)
    print(z.groupby(['source','event','sign','kind']).head(1).round(4).to_string(index=False))


if __name__=='__main__':run(sys.argv[1])
