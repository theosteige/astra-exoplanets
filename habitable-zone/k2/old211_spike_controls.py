"""Raw-count and single-bad-pixel transfer tests, exploratory and K2-only."""
import numpy as np
import pandas as pd
from astropy.io import fits

from old211_singular_pixel import OUTER, CELL, setup, make, subset, targets, prepare, estimate, joined


def input_test(a, p):
    f='archive/combined/211904757/tpf_16.fits.gz'
    with fits.open(f,memmap=False) as hd:
        d=hd[1].data
        k=np.searchsorted(d['CADENCENO'],a.nos)
        assert np.array_equal(d['CADENCENO'][k],a.nos)
        h=hd[1].header
        gain=float(h['GAIN'])
        exposure=h['INT_TIME']*h['NUM_FRM']
        fields={s:np.asarray(d[s][k][:,a.grid[:,1],a.grid[:,0]],float)
                for s in ('RAW_CNTS','FLUX','FLUX_BKG')}
        quality=np.asarray(d['QUALITY'][k],int)
    factor=gain/exposure
    # Timing second differences of one cadence against its two immediate neighbors.
    use=np.flatnonzero((np.diff(a.nos)[:-1]==1)&(np.diff(a.nos)[1:]==1))+1
    use=use[(quality[use-1]==0)&(quality[use]==0)&(quality[use+1]==0)]
    dy={s:y[use]-.5*(y[use-1]+y[use+1])for s,y in fields.items()}
    i=np.flatnonzero(a.nos[use]==CELL[0]).item()
    j=np.flatnonzero((a.grid[:,0]==CELL[1])&(a.grid[:,1]==CELL[2])).item()
    da=dy['RAW_CNTS']*factor
    db=dy['FLUX']
    dc=dy['FLUX_BKG']
    tr=(abs(a.t[use]-p[0])>.6)
    ratio=(db+dc)/np.where(abs(da)<3.,np.nan,da)
    k1=abs(da[:,j])>=3.
    med_ratio=np.nanmedian(ratio[tr & k1,j])
    rows=[]
    for b,(col,row) in enumerate(a.grid):
        rows.append(dict(col=col,row=row,mission=a.ap['pipeline'][b],cadence=CELL[0],
                         gain_e_per_count=gain,integration_s=exposure,
                         delta_raw_counts=dy['RAW_CNTS'][i,b],delta_est_e_s=da[i,b],
                         delta_flux_e_s=db[i,b],delta_bkg_e_s=dc[i,b],
                         difference_e_s=db[i,b]+dc[i,b]-da[i,b],
                         n_off=int(np.sum(tr)),off_ratio=np.nanmedian(ratio[tr,b]),
                         n_scale=int(np.isfinite(ratio[tr,b]).sum())))
    pd.DataFrame(rows).to_csv(OUTER/'spike_input.csv',index=False)
    print('Raw',dy['RAW_CNTS'][i,j],'counts, expected',da[i,j],'calibrated',db[i,j],
          'BKG',dc[i,j],'median factor in',int(np.sum(tr & k1)),'neighbor differences',med_ratio,flush=True)


def inject():
    setup()
    a=make(16)
    p=targets()[16]
    input_test(a,p)
    base=pd.read_csv(OUTER/'injections.csv')
    controls=base[base.campaign==16]
    assert len(controls)==96
    amp=p[3]
    spike=55.5
    clone=subset(a,abs(a.t-p[0])>=.32)
    rows=[]
    for i,row in enumerate(controls.itertuples()):
        info=prepare(clone,row.reference_bkjd,p)
        pos=np.argmin(abs(info[0].rel))
        if info[0].h[pos]<.80:
            continue
        for sign in (1,-1):
            for label,mode,extra in [('clean','base',0.),('symmetric','clip_8',0.),
                                     ('spike','base',spike),('spike_symmetric','clip_8',spike),
                                     ('spike_known','synthetic_cell',spike)]:
                try:
                    z,flags,scaled=estimate(info,mode,insert=amp*sign,extra=extra)
                except (ValueError,np.linalg.LinAlgError):
                    rows.append(dict(shift=i,sign=sign,variant=label,ok=False))
                    continue
                z.delta=z.delta*sign
                f=joined([z])
                if sign==1 and label=='clean':
                    assert abs(f['estimate']-row.estimate)<1.e-6
                mask=any(q['cadence']==int(z.tag[pos]) and q['row']==4 and q['col']==3 for q in flags)
                rows.append(dict(shift=i,sign=sign,variant=label,ok=True,bkjd=row.reference_bkjd,
                                 inserted_ppm=amp*sign,pulse=extra,cadence=z.tag[pos],n_masked=len(flags),
                                 flagged=mask,**f))
        if i%24==23:
            print('Calculated',i+1,'of',len(controls),'C16 analogs',flush=True)
    t=pd.DataFrame(rows)
    t.to_csv(OUTER/'spike_controls.csv',index=False)
    pool=[]
    for (sign,variant),s in t.groupby(['sign','variant']):
        m=s[s.ok]
        pool.append(dict(sign=sign,variant=variant,n_tried=len(s),n_ok=len(m),
                         n_flagged=int(m.flagged.sum()),n_masks=int(m.n_masked.sum()),
                         depth_median=m.estimate.median(),depth_q16=m.estimate.quantile(.16),
                         depth_q84=m.estimate.quantile(.84),r50=m.grid_r.median(),r95=m.grid_r.quantile(.95),
                         r_at_least_5=int((m.grid_r>=5.).sum()),
                         dchi_at_least_59=int((m.grid_target_delta>=59.).sum()),
                         r_at_least_1p402=int((m.grid_r>=1.402).sum())))
    result=pd.DataFrame(pool)
    result.to_csv(OUTER/'spike_summary.csv',index=False)
    print(result.round(2).to_string(index=False),flush=True)


if __name__=='__main__':
    inject()
