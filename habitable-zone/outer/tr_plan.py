"""Timing-based injection locations, roster confirmation and explicit discovery hurdles."""
from tr_transits import *
def injections():
    candidates=[]
    for q,t,rec in source_times():
        i=int(q['number'])
        if i not in D_KEYS:continue
        Rstar=num(q['R']);w=.8*1.8149*Rstar*(1.4*num(q['pin'])/num(q['M']))**(1./3.)
        win=[]
        for day in np.unique(np.floor(t)):
            h=(t[np.floor(t)==day]-day)*24.;x=np.unique(np.floor(h/STEP))*STEP+.5*STEP
            g=np.arange(np.ceil((x.min()+1.4*w)/STEP),np.floor((x.max()-1.4*w)/STEP)+1)*STEP
            if len(g)==0:continue
            k=np.searchsorted(x,g[None,:]+np.array([-1.4,-.66,-.40,.4,.66,1.4])[:,None]*w)
            score=(k[1]-k[0])+(k[3]-k[2])+(k[5]-k[4])
            ratio=np.minimum(k[1]-k[0],k[5]-k[4]);score=score+ratio
            j=np.argmax(score);win.append((int(score[j]),-day,g[j]))
        k,D,h=max(win)
        candidates.append(dict(number=i,day=int(-D),hour=round(float(h),8),width=round(float(w),8),score=int(k),R=Rstar))
    return candidates
def later():
    p=Path('../k2/design/imaged/sample.csv')
    if dig(p)!='a66d4a902daa1275207cf0d8bfc8d5b4a33555d56c29752afb69bd010d0c73e3':raise ValueError('K2 update')
    subset=sorted(t['epic']for t in fieldlist(p,['epic']))
    if len(subset)!=12 or set(subset)-{x['epic']for x in read(R/'fresh.csv')}:raise ValueError('outside K2')
    jwrite(R/'imaged.json',dict(epic=subset,input=dig(p),prior=dig(R/'fresh.csv')))
def plan():
    if DLOCK.exists():raise ValueError('sealed')
    later();keep=injections();write(R/'injections.csv',keep)
    calls,t=roles();print(len(calls),len(t),len(keep),min(x['score']for x in keep))
if __name__=='__main__':plan()
