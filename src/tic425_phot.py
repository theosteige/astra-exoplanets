"""Profile of all nine epochs, other signals marginalized or subtracted.
S13 measurements use independently frozen predictions from the TPF sectors.
"""
from tic425_pixels import *
from multi_residual import getcurve,joint
from scipy.special import logsumexp
from hip_auxlikelihood import projector,grid
from tic197_aux import odds
def region(s,cy,source='pdc',how='sub',deg=1,width=3.,binwin=1,delta_h=0.,q=None):
    m=body(0)if q is None else q
    tc=m.epoch+cy*m.period+delta_h/24.;v=copy(lc(T,s,source))
    if how=='mask':v.ok=v.ok&~masks(v.t,0)
    w=vis(v,T,tc,m.days,cy,fac=0.,degree=deg,width=width,binwin=binwin)
    if w is None:return
    w.g=template(m,w.x,w.dt)
    w.raw=w.y.copy()
    extra=0;overlap=0.
    w.known=np.zeros_like(w.y)
    for b in models()[1:]:
        dt=delta(w.t,b.period,b.epoch)
        x=template(b,dt,w.dt)
        if sum(x>.01)<1:continue
        extra+=1
        loss=x*b.depth
        w.known+=loss
        overlap+=loss@w.g/(w.g@w.g)
        if how=='sub':w.y=w.y+loss
        if how=='free':w.X=np.column_stack([w.X,-x])
        if how=='robust':
            gx=np.gradient(x)
            w.X=np.column_stack([w.X,-x,gx])
    w.extra=extra;w.overlap=overlap
    if np.linalg.matrix_rank(w.X)<w.X.shape[1]:return
    return w
def allvis(source='pdc',how='sub',deg=1,width=3.,binwin=1):
    for s in [13]+SECS:
        for j,cy,mid in events(s):
            if j!=0:continue
            w=region(s,cy,source,how,deg,width,binwin)
            if w is not None:yield w
def tests():
    forecast()
    a=[];b=[];m=body(0)
    for mode in ['pdc','sap']:
        for deg,how,width in [(1,'sub',3.),(1,'free',3.),(1,'mask',3.),(1,'robust',3.),(1,'raw',3.),(2,'sub',3.),(2,'free',3.),(1,'sub',4.2)]:
            base=dict(source=mode,how=how,deg=deg,width=width)
            records=[]
            for w in allvis(mode,how,deg,width):
                g=getcurve(w)
                z=evaluate(w,m.depth,model=w.g)
                a.append(dict(**base,extra=w.extra,other=w.overlap,**z))
                records.append((w,g))
            for tag,selection in [('pred',lambda v:v.s==13),('disc',lambda v:v.s!=13),('all',lambda v:True),('clean',lambda v:v.cy not in [-27,128]),('odd',lambda v:v.cy%2==1),('even',lambda v:v.cy%2==0),('early',lambda v:v.s<=27),('late',lambda v:v.s>27)]:
                y=[g for w,g in records if selection(w)]
                if not len(y):continue
                b.append(dict(**base,tag=tag,**joint(y,m.depth)))
    a=pd.DataFrame(a);b=pd.DataFrame(b)
    a.to_csv(HOME/'event_profiles.csv',index=False);b.to_csv(HOME/'depths.csv',index=False)
    print(a.query('source=="pdc" and how=="sub" and width==3 and deg==1')['s cy t N nin extra other depth lo hi sc delta'.split()].round(3).to_string(index=False))
    print(b.query('tag in ["pred","all","clean","odd","even"] and how=="sub" and width==3 and deg==1').round(2).to_string(index=False))
def compare(n=2048,seed=291103):
    # Posterior predictive check. Compare the model with only previously
    # known transits to those transits plus the additional ephemeris.
    # Use the same nuisance-noise weights on each side of the comparison.
    rng=np.random.default_rng(seed)
    data=[forecast(),samples(1),samples(2)]
    draws=[list(d.iloc[rng.integers(len(d),size=n)].itertuples())for d in data]
    rows=[];detail=[]
    for source in ['sap','pdc']:
        seq=[]
        for cy in [-27,-26]:
            w=region(13,cy,source,how='raw')
            def predict(m,trial):
                if trial:
                    x=w.t-(m.epoch+m.period*cy)
                else:x=delta(w.t,m.period,m.epoch)
                if np.min(abs(x))>m.days:return np.zeros(len(x))
                return template(m,x,w.dt)*m.depth
            v=np.array([[predict(m,j==0) for m in d]for j,d in enumerate(draws)])
            known=v[1]+v[2]
            null=w.y[:,None]+known.T
            alt=null+v[0].T
            comp=w.y[:,None]+v[0].T
            for deg in (1,2):
                X=basis(w.x,degree=deg)
                def score(A):
                    out=[]
                    for amp,rho in grid():
                        c,F=projector(w.x,X,w.err,amp,rho)
                        out.append(c-.5*np.sum(F(A)**2,axis=0))
                    return logsumexp(out,axis=0)
                allz=np.vstack([score(q)for q in (null,alt,comp)])
                rec=dict(source=source,cy=cy,deg=deg,n=len(w.t))
                seq.append((deg,allz))
                detail.append(pd.DataFrame(dict(**rec,draw=np.arange(n),base=allz[0],both=allz[1],only=allz[2])))
                z=logsumexp(allz,axis=1)
                rows.append(dict(**rec,gain=z[1]-z[0],vs_single=z[1]-z[2],medgain=np.median(allz[1]-allz[0]),fpos=np.mean(allz[1]>allz[0])))
        for deg in (1,2):
            joint=np.sum([a for k,a in seq if k==deg],axis=0)
            z=logsumexp(joint,axis=1)
            rows.append(dict(source=source,deg=deg,cy=999,n=n,gain=z[1]-z[0],vs_single=z[1]-z[2],medgain=np.median(joint[1]-joint[0]),fpos=np.mean(joint[1]>joint[0])))
    tab=pd.DataFrame(rows);tab.to_csv(HOME/'predictions.csv',index=False)
    pd.concat(detail,ignore_index=True).to_parquet(HOME/'predictions.parquet',index=False)
    print(tab.round(4).to_string(index=False))
if __name__=='__main__':
    for q in sys.argv[1:]:dict(tests=tests,compare=compare)[q]()
