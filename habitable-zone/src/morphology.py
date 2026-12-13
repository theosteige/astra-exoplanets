"""Compare a fixed-duration event with a step and correlated variability.

This is a discovery diagnostic. The star, duration and event center were
selected using these same data. The ratios therefore cannot establish a
false-positive probability, global significance, or a dynamical mass.
"""
from mixed_review import np,pd,Path,OUT,sys,mad,shape,measure,json
from local_clock import unpack,REPORT,stamp
from recovery import ACTUAL
from scipy.special import log_ndtr,logsumexp
from scipy.linalg import cho_factor,cho_solve
def fit(t,y,ex,b,tau,approx,degree=1,sign=1):
    sl=slice(*np.searchsorted(t,[b-tau*3.06,b+tau*3.06]))
    x=(t[sl]-b)/tau;s=ex[sl]/86400./tau;f=y[sl].astype(float)
    if len(x)<11 or min(sum(x<-.7),sum(x>.7))<3 or sum(s[abs(x)<.50])<.4 or np.median(f)<=0:return
    z=(f/np.median(f)-1.)*1.e6
    ok=(np.diff(x)<1.55*np.median(s))&(abs(x[1:])>.72)&(abs(x[:-1])>.72)
    diff=np.diff(z)
    sd=max(8.,mad(diff[ok]if sum(ok)>=5 else diff)*.707107)
    u=np.sqrt(np.median(s)/s)*sd
    # Widen the errors of isolated large excursions in both directions.
    if len(z)>2:
        a=z[1:-1]-z[:-2];v=z[1:-1]-z[2:]
        excess=np.where(a*v>0,np.minimum(abs(a),abs(v)),0.)
        u[1:-1]=np.hypot(u[1:-1],np.maximum(0.,excess-5.*sd))
    # Transit and change-point times get identical discrete center priors.
    # Step amplitudes are symmetric. The proposed dip uses a half-normal.
    centers=np.linspace(-.55,.55,23)
    shapes=np.vstack([shape((x-j)/d,s/d,.16)for d in [.82,1.,1.22]for j in centers])
    steps=np.vstack([.5*np.tanh((x-j)/np.hypot(width,.43*s))for width in [.035,.12,.32]for j in centers])
    g=np.vstack([-sign*shapes,steps])
    n=len(shapes);amp=max(approx,sd*.5)
    # One amplitude scale for both families. Marginalize an unknown baseline.
    basis=np.vander(x,degree+1,increasing=True)
    dx=abs(x[:,None]-x[None,:]);records=[];levels=[]
    for red,time in [(0.,.3),(.25,.35),(.52,.42),(.72,1.0),(1.2,.42),(1.7,1.3),(3.4,1.3)]:
        h=dx*np.sqrt(3.)/time
        C=(red*sd)**2*(1+h)*np.exp(-h)+np.diag(u*u)
        chol=cho_factor(C,check_finite=False)
        V=cho_solve(chol,np.eye(len(z)),check_finite=False)
        B=basis.T@V@basis
        Q=V-V@basis@np.linalg.solve(B,basis.T@V)
        L=-.5*(2*np.log(np.diag(chol[0])).sum()+np.linalg.slogdet(B)[1]+z@Q@z)
        levels.append(L)
        U=np.sum((g@Q)*g,axis=1);v=g@(Q@z)
        W=np.maximum(U,0)+1./amp**2
        val=-.5*np.log(W*amp**2)+.5*v*v/W
        val[:n]+=np.log(2.)+log_ndtr(v[:n]/np.sqrt(W[:n]))
        records.append(L+val)
    a=logsumexp(records,axis=0)-logsumexp(levels)
    planet=logsumexp(a[:n])-np.log(n);edge=logsumexp(a[n:])-np.log(n)
    i=np.argmax(a[n:]);j=np.argmax(a[:n])
    return dict(n=len(z),white=sd,ln_transit=planet,ln_step=edge,ln_difference=planet-edge,center_transit=centers[j%len(centers)],center_step=centers[i%len(centers)],deg=degree)
def compare(data,b,p,tau,depth,sg=1):
    parts=[]
    for m,t,f,s,e in data:
        if len(t)<12:continue
        for j in range(int(np.ceil((t[0]-b-tau*.52)/p)),int(np.floor((t[-1]-b+tau*.52)/p))+1):
            for degree in [1,2]:
                for name,y in [('p',f),('s',s)]:
                    a=fit(t,y,e,b+p*j,tau,depth,degree,sg)
                    if a:parts.append(dict(visit=m.get('SECTOR',m.get('QUARTER')),cycle=j,center=b+p*j,channel=name,**a))
    return parts
def run():
    out=[]
    for folder in ['strong1','round3','gj283','round1']:
        root=REPORT/folder
        tri=json.loads((root/'triggers.json').read_text())['trials']
        for trial in tri:
            tic=trial['tic']
            if folder=='round3'and tic not in [365331306,233609595]:continue
            if folder=='round1'and tic not in [36724086,212961494]:continue
            pred=trial['selected']
            data=[(m,t,p,s,n*120.)for m,t,p,s,n in unpack(tic)]
            r=compare(data,pred['btjd'],pred['period'],pred['hours']/24.,pred['depth_ppm'])
            print(tic,[(a['visit'],round(a['ln_transit'],1),round(a['ln_step'],1))for a in r if a['deg']==1 and a['channel']=='p'],flush=True)
            for a in r:out.append(dict(tic=tic,tag=folder,**a))
    for tic,depth in [(52005579,1215),(150428135,613),(271971130,4774),(198485881,4525)]:
        name,p,b,dh=ACTUAL[tic]
        data=[(m,t,f,s,n*120.)for m,t,f,s,n in unpack(tic)]
        r=compare(data,b,p,dh/24.,depth)
        for a in r:out.append(dict(tic=tic,tag=name,**a))
    d=pd.DataFrame(out)
    d.to_csv(REPORT/'discovery/morphology.csv',index=False)
    print(d[(d.channel=='p')&(d.deg==1)].groupby('tic')[['ln_transit','ln_step','ln_difference']].sum().round(2).to_string())
if __name__=='__main__':run()
