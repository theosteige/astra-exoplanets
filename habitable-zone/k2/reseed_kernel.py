"""Paired C5+C18 clock scan with explicit regressors in each local matched filter."""
from types import SimpleNamespace as NS
import numpy as np
from coherent_kernel import kernel,same,FIELDS,STEP,phase
from return19_score import prepare,shape,sparse,CAD,scale

WINDOW=7.4
STRIDE=3.7
SCALES=(.45,.63,.81,1.,1.22,1.50)
TOP=16


def nested(raw,mode='PDC',injection=None):
    # A fixed partition assigns a single background and independent variance to
    # each candidate center. Windows overlap but a center is never double-counted.
    t=np.asarray(raw['TIME'],float)
    lo,hi=np.nanmin(t),np.nanmax(t)
    segments=[]
    k=max(1,int(np.ceil((hi-lo)/STRIDE)))
    for left,right in zip(np.linspace(lo,hi,k+1)[:-1],np.linspace(lo,hi,k+1)[1:]):
        mid=max(lo+.5*WINDOW,min(hi-.5*WINDOW,.5*(left+right)))
        sel=np.flatnonzero(abs(t-mid)<.5*WINDOW)
        block={key:raw[key][sel] for key in ['TIME','POS_CORR1','POS_CORR2','SAP_QUALITY',
                                              'PDCSAP_FLUX','PDCSAP_FLUX_ERR','SAP_FLUX']}
        z=prepare(block,'SAP'if mode=='SAP'else'PDCSAP',strict=mode=='clean',adjust=mode!='bare',
                   injection=None if injection is None else injection[sel])
        if z is not None:segments.append((left,right,z))
    return NS(lo=lo,hi=hi,pieces=segments,requested=k)


def profile(obj,width):
    t=obj.lo+np.arange(1+int(np.rint((obj.hi-obj.lo)/STEP)))*STEP
    values=np.zeros((len(t),2),float)
    for a,b,s in obj.pieces:
        idx=np.where((t>=a)&(t<b))[0]
        q=t[idx]
        # The width is fixed within a profile. Exact cadence-integration and
        # nuisance projection are applied to the data and to every template.
        H=sparse(s.t,np.array([[0.,width,.13,1.]]),q)
        proj=H@s.Q
        sq=H.multiply(H)
        raw=np.asarray(sq.sum(axis=1)).ravel()
        info=np.maximum(1.e-18,raw-np.sum(proj*proj,axis=1))
        support=np.asarray(H.sum(axis=1)).ravel()*CAD/(.87*width)
        peak=sq.max(axis=1).toarray().ravel()/np.maximum(1.e-18,raw)
        z=-(H@s.y)/(np.sqrt(info)*s.sigma)
        use=(support>=.57)&(peak<=.82)&(info>=.20*raw)&(raw>0.)
        values[idx[use],0]=z[use];values[idx[use],1]=np.sqrt(info[use])/s.sigma
    good=values[:,1]>0
    if good.sum()<120:return
    values/=max(1.,scale(values[good,0]))
    values[:,0]=np.clip(values[:,0],-8.,8.)
    assert np.isfinite(values).all()
    return values,.5*(t[0]+t[-1])


def search(r,sets):
    hits=[];counts=[]
    for f in SCALES:
        d=max(1.45*CAD,f*r.dur_h/24.)
        lo=max(3.,.86*r.prv,r.prg*(d*24./(1.38*r.dur_h))**3)
        hi=min(126.,1.08*r.pem,r.prg*(d*24./(.29*r.dur_h))**3)
        if r.control:lo=2.10;hi=44.
        if lo>=hi:continue
        a,b=(profile(sets[c],d)for c in (5,18))
        if not a or not b:continue
        u,s=a;v,t=b
        q=np.zeros((4*TOP,len(FIELDS)),float);steps=np.zeros(3,float)
        good=kernel()(u.ctypes.data,len(u),s,v.ctypes.data,len(v),t,STEP,d,lo,hi,
                      TOP,q.ctypes.data,steps.ctypes.data)
        assert good==1
        counts.append(dict(d=d,minimum=lo,maximum=hi,tiles=int(steps[0]),pairs=int(steps[1]),evaluated=int(steps[2]),
             retained=int(np.sum(q[:,0]>0)),usable5=np.mean(u[:,1]>0.),usable18=np.mean(v[:,1]>0.)))
        for row in q[q[:,0]>0]:
            a=dict(zip(FIELDS,row));p=a['period'];a['sign']=int(a['sign'])
            a['radius']=r.r*109.076*np.sqrt(1.e-6*a['depth'])
            a['dr']=24.*d/(r.dur_h*(p/r.prg)**(1./3.))
            a['flux']=r.lum/((p/365.256)**(4./3.)*r.mass**(2./3.))
            a['events']='pair'if a['n']==2 else'many'
            hits.append(a)
    chosen=[]
    for sg in (1,-1):
        for group in ('pair','many'):
            subset=[]
            for a in sorted(hits,key=lambda row:-row['rating']):
                if a['sign']!=sg or a['events']!=group:continue
                if any(same(a,b)for b in subset):continue
                a['rank']=len(subset)+1;subset.append(a)
                if len(subset)==TOP:break
            chosen+=subset
    return chosen,counts


def event(s,tc,d,sign):
    h=shape(s.t-tc,d)
    keep=h>.1
    if keep.sum()<2:return
    numerator=sign*-s.y
    g=h-s.Q@(s.Q.T@h);w=g@g
    if w<.20*(h@h)or (h@h)<=0.:return
    support=h.sum()*CAD/(.87*d)
    if support<.57 or max(h*h)/(h@h)>.82:return
    amp=g@numerator;dep=amp/w;err=s.sigma/np.sqrt(w)
    part=g[keep]*numerator[keep]
    lev=1.-(s.Q[keep]**2).sum(axis=1)
    if np.any(lev<=1.e-8):return
    left=np.maximum(1.e-9,w-g[keep]**2/lev)
    omitted=amp-part/lev
    score=omitted/np.sqrt(left)/s.sigma
    wings=(np.abs(s.t-tc)<1.8*d)&(~keep)
    flank=max(np.abs(numerator[wings]))/s.white if wings.any()else 0.
    residue=numerator-dep*g
    chi=np.sqrt(np.mean(residue[keep]**2))/s.white
    return dict(tc=tc,n=int(sum(keep)),coverage=support,sigma=s.sigma,white=s.white,depth=dep,err=err,z=dep/err,
                worst=min(score),peak=max(part)/max(1.e-9,amp) if amp>0. else 1.,wings=flank,chi=chi)


def events(sets,h):
    result=[]
    p=h['period'];t0=h['epoch'];d=h['duration']
    for c,b in sets.items():
        for i in range(int(np.ceil((b.lo-t0)/p)),int(np.floor((b.hi-t0)/p))+1):
            tc=t0+i*p
            s=next((q for left,right,q in b.pieces if left<=tc<right),None)
            if not s:continue
            v=event(s,tc,d,h['sign'])
            if v:result.append(dict(camp=c,cycle=i,**v))
    return result


def reduce(rows):
    a=np.asarray([r['z']for r in rows])
    weights=np.asarray([1./r['err']for r in rows])
    usable=bool(len(a)>1 and len({r['camp']for r in rows})==2)
    if not usable:return dict(n=len(rows),both=False,z=0.,depth=0.,drop=0.,odd=0.,z5=0.,z18=0.,scatter=0.,worst=0.,core=0.,wings=0.)
    def z(m):
        return (a[m]@weights[m])/np.linalg.norm(weights[m])if np.any(m)else 0.
    norm=np.linalg.norm(weights);sn=a@weights/norm;dep=sn/norm
    odd=np.array([r['cycle']%2 for r in rows],bool)
    alt=0.
    if np.any(odd)and np.any(~odd):alt=(z(odd)*np.linalg.norm(weights[~odd])-z(~odd)*np.linalg.norm(weights[odd]))/norm
    one=np.array([r['camp']==5 for r in rows])
    worst=np.array([r['worst']for r in rows])
    return dict(n=len(a),both=True,z=sn,depth=dep,drop=z(np.arange(len(rows))!=np.argmax(a)),odd=alt,
                z5=z(one),z18=z(~one),scatter=np.sqrt(max(0.,a@a-sn*sn)/(len(a)-1)),
                worst=worst@weights/norm,core=max(r['chi']for r in rows),wings=max(r['wings']for r in rows))
