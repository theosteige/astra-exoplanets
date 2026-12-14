"""Independent secondary-transit evidence using empirically calibrated spectra.

This diagnostic holds the solar-mass normalization of the binary density
fixed down to the lowest mass. It uses the archived TRICERATOPS transit
model but is not a package FPP. Brightness in Kepler controls dilution and
the same coeval model supplies Gaia and i-band contrasts to the joint test.
"""
import epic211_faint_likelihood as f
from epic211_faint_likelihood import np,pd,ml,TOP,DIR,Path,qmc,qpdf,M,logsumexp
from scipy.special import betaincinv
import sys,time,hashlib
from functools import lru_cache
OUT=DIR.parent/'ultracool'
from epic211_late_colors import SOURCE, LR, BUCKET, MASS, LAWS, physical
def evidence(inputs,law,seed,exponent):
    n=2**exponent
    u=qmc.Sobol(5,scramble=True,seed=seed).random_base2(exponent)
    primary=law=='target'
    m=np.full(n,M) if primary else .06+.04*u[:,0]
    if primary:
        r,t,frac=f.properties(m,'target','mam')
    else:
        phys=physical(m,law)
        r,t=phys['r'],phys['t']
        frac=1./(1.+10.**(.4*phys['kp']))
    u1,u2=f.coefficients(m,r,t)
    rp,weight,flat=f.radii(u[:,1],m)
    p,ex=inputs['primary'][3:5]
    e=betaincinv(.867,3.03,u[:,2]); w=360.*u[:,3]
    a=(ml.G*m*ml.Msun*(p*86400./(2.*np.pi))**2)**(1./3.)
    size=(rp*ml.Rearth+r*ml.Rsun)/a
    g=size*(1.+e*np.sin(np.deg2rad(w)))/(1.-e**2)
    live=np.where((size<=1.-e)&(g<=1.))[0]
    inc=np.rad2deg(np.arccos(np.minimum(u[:,4]*g,1.)))
    w=90.-w
    prior=np.ones(n) if primary else qpdf(m/M)*.04/(M-.1)
    logwt=np.log(g*prior/n)
    nb=1 if primary else len(MASS)-1
    im=np.zeros(n,dtype=int)if primary else np.searchsorted(MASS,m,side='right')-1
    ir=np.searchsorted(BUCKET,rp,side='right')-1
    assert np.all((ir>=0)&(ir<len(BUCKET)-1)&(im>=0)&(im<nb))
    ret={};scattered=0
    # A tiny difference between measured-covariance cadence and pipeline
    # defaults is handled by a separate forward evaluation.
    for case,item in inputs.items():
        ts,_,_,P,dt,_=item
        assert abs(P-p)<1.e-4
        for start in range(0,len(live),1024):
            j=live[start:start+1024]
            args=rp[j],np.full(len(j),P),inc[j].copy(),a[j],r[j],u1[j],u2[j],e[j],w[j]
            y=ml.simulate_TP_transit_p(ts,*args,companion_fluxratio=frac[j],
                             companion_is_host=not primary,exptime=dt,nsamples=20)
            if not np.isfinite(y).all():raise RuntimeError('nonfinite')
            # An opaque object cannot remove more than all the host light.
            # Quantify and bound numerical integration excursions.
            if not primary:
                scattered+=int(np.sum(np.min(y,axis=1)<1.-frac[j]-1.e-8))
                y=np.clip(y,(1.-frac[j])[:,None],1.)
            if start==0:
                for k in [0,1,4,6,11,13,28]:
                    v=j[k]
                    truth=ml.simulate_TP_transit(ts,rp[v],P,inc[v],a[v],r[v],u1[v],u2[v],e[v],w[v],
                          companion_fluxratio=frac[v],companion_is_host=not primary,exptime=dt,nsamples=20)
                    if not primary:truth=np.clip(truth,1.-frac[v],1.)
                    np.testing.assert_allclose(y[k].ravel(),truth.ravel(),atol=1.e-8,rtol=0.)
            for lab,score in f.statistics(item,y).items():
                if lab not in ('base','mild','noise','tail5','bias'):continue
                for tag,alpha in [('radius',weight),('flat',flat)]:
                    z=score+logwt[j]+np.log(alpha[j])
                    dest=ret.setdefault(case+'_'+tag+'_'+lab,np.full((2,nb,len(BUCKET)-1),-np.inf))
                    for k in [1,2]:np.logaddexp.at(dest[k-1],(im[j],ir[j]),z*k)
    return ret,scattered
def run(laws,exponent,count):
    f.preflight()
    OUT.mkdir(parents=True,exist_ok=True)
    all_inputs={k:f.data(k) for k in ['primary','sff','pdc','measured']}
    print({k:(len(v[0]),v[3:5])for k,v in all_inputs.items()},flush=True)
    start=time.monotonic()
    for law in laws:
        dest=OUT/f'grid_{law}_{exponent}.npz'
        seeds=np.arange(5238700,5238700+count)+1000*(law=='target')
        if dest.exists():
            with np.load(dest)as d:assert np.array_equal(d['seeds'],seeds)
            continue
        acc={};errors=[]
        for seed in seeds:
            each,err=evidence(all_inputs,law,int(seed),exponent)
            errors.append(err)
            for k,v in each.items():acc.setdefault(k,[]).append(v)
            print(law,seed,err,round(logsumexp(each['primary_radius_base'][0]),3),round(time.monotonic()-start,1),flush=True)
        np.savez_compressed(dest,**{k:np.stack(v)for k,v in acc.items()},
                    seeds=seeds,size=2**exponent,mass=MASS,radius=BUCKET,clipped=errors)
if __name__=='__main__':run(sys.argv[1].split(','),int(sys.argv[2]),int(sys.argv[3]))

