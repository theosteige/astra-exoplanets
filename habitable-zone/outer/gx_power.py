"""Evaluate cadence-only prospects and idealized detection rates, without epochs or fluxes."""
from gx_cross import *
from scipy.special import gammainc
def input_list():
    all0={}
    for start,ids,sql in queries():
        f=FOLD/('%04d.csv.gz'%start);h=FOLD/('%04d.json'%start)
        r=json.loads(h.read_bytes())
        if dig(f)!=r['output']or r['query']!=sql:raise ValueError('receipt')
        for x in read(f):
            if x['dr3_source_id']not in ids:raise ValueError('key')
            all0.setdefault(x['dr3_source_id'],[]).append(x)
    return all0
def match():
    safe();G=input_list();catalog=pool();agree=[];fail=[]
    blocked=set(s for r in read(U/'late.csv')for s in r['blocked'].split())
    for t in catalog:
        i=t['source_id'];rows=G.get(i,[])
        q=[z for z in rows if z['probable_match']=='true'and num(z['angular_distance'])<400. and abs(num(z['magnitude_difference']))<.25]
        if len(q)!=1 or i in blocked:
            fail.append(dict(source_id=i,n=len(rows),reason='later guard'if i in blocked else 'ambiguous or no match'));continue
        x=q[0];pm=pos(t,num(x['ref_epoch']));dp=vec(num(x['ra']),num(x['dec']));sep=np.linalg.norm(pm-dp)*206265.
        bits=[]
        if sep>.40 or not np.isfinite(sep):bits.append('position')
        if num(x['parallax'])<10. or abs(num(x['parallax'])/num(t['parallax'])-1.)>.10:bits.append('distance')
        if x['unreliable_astrometry']!='false'or x['unreliable_g_photometry']!='false'or x['blended']!='0':bits.append('flags')
        if num(x['ruwe'])>1.35 or num(x['ipd_frac_multi_peak'])>1 or num(x['ipd_frac_odd_win'])>5:bits.append('contamination')
        if x['phot_variable_best_class']not in ('','SOLARLIKE'):bits.append('variable')
        vf=num(x['phot_g_mean_flux']);e=num(x['phot_g_mean_flux_error']);n=num(x['phot_g_n_obs']);nmatch=num(x['astrometric_matched_transits'])
        if not np.isfinite(n+nmatch+vf+e)or min(vf,e,n,nmatch)<=0.:bits.append('coverage')
        if bits:fail.append(dict(source_id=i,n=len(rows),reason=' '.join(bits)));continue
        nfov=max(1,min(int(nmatch),round(n/8.5)));gerr=max(.001,e/vf*np.sqrt(nfov))
        a={k:t[k]for k in ('source_id','tic','ra16','dec16','pmra','pmdec','parallax','radius','mass','teff','pin','pout','depth16','depth25','n_2m','tm')}
        a.update(G=num(x['phot_g_mean_mag']),dr4=x['source_id'],sep=round(sep,5),parallax4=num(x['parallax']),ruwe4=num(x['ruwe']),ecliptic=num(x['ecl_lat']),galactic=num(x['b']),class4=x['phot_variable_best_class'],nccd=int(n),nastro=int(nmatch),nvis=int(x['visibility_periods_used']),nobs=nfov,proxy_ppm=round(gerr*1e6,3))
        agree.append(a)
    dup=Counter(s['dr4']for s in agree)
    for t in agree:
        if dup[t['dr4']]>1:fail.append(dict(source_id=t['source_id'],n=1,reason='duplicate DR4'))
    usable=[t for t in agree if dup[t['dr4']]==1]
    write(U/'matched.csv.gz',usable);write(U/'skipped.csv.gz',fail)
    print('catalogue',len(catalog),'DR3 source keys',len(G),'records',sum(len(x)for x in G.values()),'usable',len(usable),'exclusions',Counter(x['reason']for x in fail).most_common(8))
    print('cadence, uncertainty',[(k,np.round(np.quantile([u[k]for u in usable],[0,.1,.5,.9,.99,1]),1).tolist())for k in ['nobs','nvis','proxy_ppm']])
    return usable
def model(rows):
    # Uniform in log period. Include the transit probability, average over chords.
    # Effective radius ratio for duration ignores ingress; no claim of a calibrated detection rate.
    r,m,p0,p1,n,sd=[np.array([num(t[k])for t in rows])for k in ['radius','mass','pin','pout','nobs','proxy_ppm']]
    P=p0[:,None]*(p1/p0)[:,None]**np.linspace(0.,1.,32)[None,:]
    inv=r[:,None]/(215.032*m[:,None]**(1/3)*(P/365.2568983)**(2/3))
    impacts=(np.arange(12)+.5)/12.
    summary=[];prospect=[]
    for label,x in [('10',1.),('16',1.6),('25',2.5)]:
        k=x*.0091577/r;depth=k**2
        cross=inv*(1.+k[:,None]);b=impacts[None,None,:]*(1.+k[:,None,None])
        sine=inv[:,:,None]*np.sqrt(np.maximum(0.,(1.+k[:,None,None])**2-b*b)/(1.-(b*inv[:,:,None])**2))
        duty=np.arcsin(sine)/np.pi;mean=duty*n[:,None,None]
        z=depth*1e6/sd;geometric=cross.mean(axis=1)
        stats={'p_transit':geometric,'duty':duty.mean(axis=(1,2)),'expected_hits_if_transiting':mean.mean(axis=(1,2)),'z_one':z}
        for j in [1,2,3,4,5]:
            p=np.mean(cross[:,:,None]*gammainc(j,mean),axis=(1,2))
            stats['p_geometric_'+str(j)]=p
            summary.append(dict(radius=x,min_visits=j,N=len(rows),uniform_phase_random_orientation=p.sum(),z_atleast3=p[z>=3].sum(),z_atleast5=p[z>=5].sum(),z_atleast7=p[z>=7].sum(),quality5=int(sum(z>=5))))
        for idx,q in enumerate(rows):
            prospect.append(dict(source_id=q['source_id'],radius=x,**{k:round(t[idx],9)for k,t in stats.items()}))
        print('radius',x,'single hit >5σ',sum(z>=5),'idealized 3 visits',summary[-3]['uniform_phase_random_orientation'],'with z≥5',summary[-3]['z_atleast5'])
    write(U/'idealized.csv',summary);write(U/'prospects.csv.gz',prospect)
if __name__=='__main__':model(match())
