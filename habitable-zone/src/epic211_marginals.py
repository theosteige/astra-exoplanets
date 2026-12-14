"""Record the mass-ratio-resolved TRICERATOPS integrands for an external audit.

The observer calls the installed package's original log-mean-exp, inspects
draws on the calling stack and returns that exact scalar. No prior or sampled
parameter is changed. The public calc_probs results are retained separately.
Reruns with shared seeds must agree with the standalone uninstrumented driver.
"""
from epic211_contrast import *
from triceratops import marginal_likelihoods as ml
from scipy.special import logsumexp
import time
COND=OUT/'conditional'
TEMP=Path('external_pixels/211904757/conditional')
NGRID=160
BASE_N=200000
SETTINGS={
    'primary':{},'flat':dict(flatpriors=True),'noise':dict(scale=1.5),'mild':dict(scale=1.25),
    'sff':dict(kind='K2SFF'),'pdc':dict(kind='PDC'),'noclip':dict(clip=None),
    'quad':dict(degree=2),'window':dict(window=.12),'samples':dict(nsamples=40),
    'dr4':dict(star=(.3223,.3396,3522.,12.65796)),
    'dense':dict(star=(.335,.323,3522.,12.65796)),
    'low':dict(star=(.310,.355,3472.,12.59034)),
    'omit38':dict(omit=38),'oot':dict(oot=True),'empirical':dict(background='gaia'),
    'only16':dict(campaigns=(16,)),'only518':dict(campaigns=(5,18)),
    'double':dict(scale=2.),'flatnoise':dict(scale=1.5,flatpriors=True),
}
def setup_variant(name):
    opts=SETTINGS[name]
    x,meta=prior()
    lc=prepare_folded_transit_lc(Path.cwd(),kind=opts.get('kind','FCOR'),campaigns=opts.get('campaigns',(5,16,18)),
        poly_deg=opts.get('degree',1),half_window_d=opts.get('window',.20),oot_inner_d=.055,
        clip_pos_sigma=opts.get('clip',3.5),label=name)
    q=lc.sigma_oot_rms if opts.get('oot') else lc.sigma_white
    t=lc.time_from_mid_d;f=lc.flux
    if not any(k in opts for k in ['kind','degree','campaigns','window','clip']):
        # Use the same input float representation as the direct run.
        np.testing.assert_allclose(x.time_from_mid_d,t,atol=1.e-14,rtol=0.)
        np.testing.assert_allclose(x.flux,f,atol=1.e-14,rtol=0.)
        t=x.time_from_mid_d.values;f=x.flux.values
        if not opts.get('oot'):q=meta['sigma_white_ppm']*1.e-6
    if 'omit'in opts:
        use=lc.cycle_ids!=opts['omit']
        assert (~use).sum()>0
        t=t[use];f=f[use]
    star,ap=source(None)
    if opts.get('star'):
        star.stars.loc[0,['mass','rad','Teff','plx']]=opts['star']
    if opts.get('background'):
        assert hasattr(star,'trilegal_fname')
        star.trilegal_fname=str(F/'211904757_gaia_background.csv')
    star.calc_depths(tdepth=DEPTH_NOMINAL,all_ap_pixels=ap,dilution_corrected=True)
    args=dict(time=t,flux_0=f,flux_err_0=q*opts.get('scale',1.),P_orb=meta['period_d'],
           contrast_curve_file=str(OUTC/'primary.csv'),filt='Vis',parallel=False,drop_scenario=[],
           verbose=0,flatpriors=opts.get('flatpriors',False),exptime=EXPTIME_K2_LC_D,
           nsamples=opts.get('nsamples',20))
    print(name,len(t),args['flux_err_0'],list(star.stars.loc[0,['mass','rad','Teff','plx']]),flush=True)
    return star,args
def observer():
    original=ml._log_mean_exp
    evid={};masses={};llgrid={};tails={};fullweights={}
    def watch(logw,*,N_total):
        result=original(logw,N_total=N_total)
        fr=sys._getframe(1)
        call=fr.f_code.co_name
        if not call.startswith('lnZ_'):return result
        scenario={'TTP':'TP','TEB':'EB'}.get(call[4:],call[4:])
        if scenario in evid:scenario+='x2P'
        assert scenario not in evid,scenario
        evid[scenario]=float(result)
        l=fr.f_locals
        if call[4:] in ('PTP','PEB','STP','SEB'):
            lnraw=l['lnL_twin' if scenario.endswith('x2P')else 'lnL']
            q=l['qs_comp']
            m1=float(l['M_s'])
            assert np.allclose(logw,lnraw+l['lnprior_companion'],equal_nan=True,rtol=0.,atol=0.)
            keep=np.isfinite(lnraw)
            # All finite orbital geometries retained including negligible weights.
            loc=q[keep];raw=lnraw[keep]
            assert (loc>0).all() and (loc<=1.000001).all()
            masses[scenario]=m1
            edges=np.linspace(0.,1.,NGRID+1)
            ix=np.clip(np.searchsorted(edges,loc,side='right')-1,0,NGRID-1)
            per=np.full(NGRID,-np.inf)
            np.logaddexp.at(per,ix,raw)
            llgrid[scenario]=per-np.log(N_total)
            assert abs(logsumexp(per)-logsumexp(raw))<1e-8 or (len(raw)==0)
            tails[scenario]=len(raw)
            # Re-evaluate limiting-separation calculations independently,
            # holding planet, stellar and orbital draws exactly fixed.
            # In SEB this contrast includes both members of the eclipse.
            delta=-np.asarray(l['delta_mags_list'][0])[keep]
            if call[4:]!='SEB':
                np.testing.assert_allclose(delta,-2.5*np.log10(flux_relation(loc*m1)/flux_relation(np.array([m1]))[0]),atol=1.e-8)
            law=ml.lnprior_bound_TP if scenario.endswith('TP')else ml.lnprior_bound_EB
            for case in ['primary','high','envelope','weak','none']:
                if case=='none':sep=np.full(len(delta),2.2)
                else:
                    r,b=np.loadtxt(OUTC/f'{case}.csv',delimiter=',',unpack=True)
                    sep=np.interp(delta,b,r)
                lp=law(m1,l['plx'],sep)
                expanded=np.full(N_total,-np.inf)
                expanded[keep]=raw+np.where(delta<0,-np.inf,np.minimum(0.,lp))
                value=original(expanded,N_total=N_total)
                fullweights[case+'_'+scenario]=float(value)
                if case=='primary':np.testing.assert_allclose(value,result,rtol=0.,atol=1.e-8)
        return result
    return watch,evid,masses,llgrid,tails,fullweights
def run(name,n,first,N=BASE_N):
    TEMP.mkdir(parents=True,exist_ok=True);COND.mkdir(exist_ok=True,parents=True)
    source0,args=setup_variant(name)
    begin=time.time()
    native=OUTC/('run_'+{'primary':'primary','noise':'primary-noise','flat':'primary-flat'}.get(name,'NA')+f'_2001_{N}.csv')
    tt=[]
    for seed in range(first,first+n):
        arr=TEMP/f'{name}_{N}_{seed}.npz'
        if arr.exists():
            with np.load(arr)as d:
                assert int(d['seed'])==seed and int(d['N'])==N
                tt.append(json.loads(d['record'].item()))
            continue
        t=copy.deepcopy(source0);np.random.seed(seed)
        watch,evid,masses,llgrid,tails,fullweights=observer()
        with patch.object(ml,'_log_mean_exp',watch):t.calc_probs(N=N,**args)
        probs=t.probs.copy();probs['lnZ']=t.lnZ
        z={str(r.scenario):float(r.lnZ)for r in probs.itertuples(index=False)}
        assert len(z)==len(probs)==15 and len(llgrid)==6 and set(evid)==set(z),(list(z),list(evid),list(llgrid))
        for k in z:np.testing.assert_allclose(evid[k],z[k],rtol=0.,atol=1.e-10)
        assert t.NFPP<1.e-8 and not getattr(t,'FPP_degenerate',False)
        if native.exists():
            ref=pd.read_csv(native).set_index('seed')
            if seed in ref.index:
                for k,v in z.items():np.testing.assert_allclose(v,ref.loc[seed,f'{TIC_ID}:{k}'],rtol=0.,atol=1.e-8)
        item=dict(case=name,seed=seed,N=N,M_s=masses['STP'],FPP=float(t.FPP),NFPP=float(t.NFPP),**z,**fullweights)
        np.savez_compressed(arr,seed=seed,N=N,record=json.dumps(item),**llgrid)
        tt.append(item)
        print(name,seed,round(time.time()-begin,1),round(t.FPP,7),tails['STP'],flush=True)
    tab=pd.DataFrame(tt)
    grids={}
    for i in tab.seed:
        with np.load(TEMP/f'{name}_{N}_{i}.npz')as t:
            for k in ('PTP','STP','PEB','PEBx2P','SEB','SEBx2P'):grids.setdefault(k,[]).append(t[k])
    dest=COND/f'{name}_{N}_{first}'
    tab.to_csv(dest.with_suffix('.csv'),index=False)
    grid={k:np.asarray(v)for k,v in grids.items()}
    np.savez_compressed(dest.with_suffix('.npz'),seed=tab.seed.values,N=N,**grid)
    print('recorded',name,len(tab),flush=True)
if __name__=='__main__':
    for label in sys.argv[1].split(','):run(label,*map(int,sys.argv[2:]))
