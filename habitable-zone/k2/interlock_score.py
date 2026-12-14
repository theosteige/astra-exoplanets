"""Exploratory signed repeat score, conditional on nominated discovery clocks.

The normal + Student mixture protects against treating a single extreme local
measurement as a decisive recurrence. Neither this likelihood contrast nor
a nominal sigma on discovery data is a calibrated planet probability.
"""
import warnings
import numpy as np
from scipy.special import logsumexp
from compacts_profile import challenge
from deep_run import probe
from deep_kernel import CAD,build,template
LOG2PI=np.log(2*np.pi)
NOISE=0.06
WIDE=2.5
DMAG=.12
RADII=np.exp(np.linspace(np.log(.32),np.log(2.70),141))
def logmixture(z,smear):
    # z in units of each protected event's nominal uncertainty. Heavy tail
    # is t_3 with base scale 2.5; smear is a fractional depth jitter proxy.
    w=1.+smear*smear
    narrow=np.log1p(-NOISE)-.5*(LOG2PI+np.log(w)+z*z/w)
    var=WIDE**2+smear*smear
    broad=np.log(NOISE*2./(np.pi*3.**.5))-.5*np.log(var)-2.*np.log1p(z*z/(3.*var))
    return np.logaddexp(narrow,broad)
def evidence(scores,err,rs,radii=RADII):
    # Fixed grid with equal discrete prior masses, normalized under the
    # common-depth model and under independent draws at each event.
    z=np.asarray(scores,float);e=np.asarray(err,float)
    assert len(z)==len(e) and np.all(e>0.)and np.isfinite(z).all()
    if len(z)==0:
        return dict(ln_common=0.,ln_free=0.,ln_repeat=0.,ln_less=0.,ln_mirror=0.,ln_guard=0.,
            weakest_local_z=0.,radius16=np.nan,radius50=np.nan,radius84=np.nan,repeat_n=0)
    dep=(1000.*radii/(rs*109.076))**2
    def ev(ys):
        d=dep[None,:]/e[:,None]
        ratio=logmixture(ys[:,None]-d,DMAG*d)-logmixture(ys[:,None],0.)
        total=ratio.sum(axis=0)
        norm=np.log(len(dep))
        value=logsumexp(total)-norm
        lrem=logsumexp(total-ratio,axis=1)-norm
        independent=np.sum(logsumexp(ratio,axis=1)-norm)
        return float(value),float(np.min(lrem)),float(independent),total
    pos,left,singles,w=ev(z)
    mirror=ev(-z)[0]
    cdf=np.cumsum(np.exp(w-logsumexp(w)))
    lo,mid,hi=np.interp([.16,.50,.84],cdf,radii)
    order=np.sort(z)
    # Number of events and deleting one event remain separate screens.
    guard=min(pos, pos-mirror, 2.5*left+3., pos-singles+9.)
    return dict(ln_common=pos,ln_free=singles,ln_repeat=pos-singles,ln_less=left,ln_mirror=mirror,ln_guard=guard,
        weakest_local_z=float(min(order)),radius16=lo,radius50=mid,radius84=hi,repeat_n=len(z))
def score_fixed(a,r,streams,v):
    # The archived joint.win normalizes the window before checking whether
    # four baseline points survive on either side. A gap containing no
    # cadences has no eligible weight and may raise an empty-median warning.
    with warnings.catch_warnings(record=True)as logged:
        warnings.simplefilter('always',RuntimeWarning)
        s,points,peaks,aliases=probe(streams,r,v)
    for warning in logged:
        if not str(warning.message).startswith(('Mean of empty slice','invalid value encountered in scalar divide')):
            raise warning.message
    s['empty_window_warnings']=sum(str(w.message).startswith('Mean of empty slice')for w in logged)
    h,series=challenge(a,v)
    kept=[row for row in series if row['kept']]
    zs=[x['z']for x in kept];errs=[x['error']for x in kept]
    ev=evidence(zs,errs,r.r)
    broad=bool(s['screen']and h['profile_pass'])
    # Gate on K2 measurement quality independently of absolute depth.
    repeat=(h['profile_pass']and len(kept)>=3 and s['observed']and s['protected_drop']>2.75
            and s['protected_strong']>=2 and s['protected_z']>4.8 and s['fc_z']>=3.5 and s['ss_z']>=2.0
            and s['quiet_z']>=3.25 and s['quad_z']>=2.5 and s['odd_max']<3.5
            and s['residue_median']<2.3 and s['residue_strong']<3 and s['secondary_z']<3.5)
    safety=(s['optimistic']and s['shape']and bool(repeat))
    robust=bool(safety and ev['ln_common']>=6. and ev['ln_repeat']>0. and ev['ln_less']>1. and
                   ev['ln_guard']>=5. and ev['ln_mirror']<=1.)
    return dict(**s,**h,**ev,legacy_pass=broad,repeat=bool(repeat),safety=bool(safety),robust=robust),points,peaks,aliases,series
