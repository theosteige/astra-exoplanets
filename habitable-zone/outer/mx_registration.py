"""Seal the supplementary search before opening archive measurements."""
from mx_filter import *
from mx_tess import ER,ET,EX,REG,OLD,stamp,sha,guard,json
from me_tess import verify,FZ
from pathlib import Path
def synthetic(sign,cad):
    ref=2458450.0;seed=np.random.Generator(np.random.PCG64(198401))
    r=dict(which='sim',tic='101',obj='generated',role='prospective',sign=sign,epoch_bjd=ref+1.1,period=8.41,hour=1.56,v00=0.,v01=0.,v11=0.,jitter_min=5.,r_proxy=1.3,depth_ppm=5100.)
    a={'sim':accum(1+NROT)};events=[]
    for k in range(4):
        t=ref+k*200.+np.arange(0.,26.,cad/86400.)
        m=dict(tic=101,sector=10+k,start_bjd=t.min(),end_bjd=t.max(),cadence=cad/86400.)
        p=r['period'];h=r['hour'];dt=((np.arange(17)+.5)/17.-.5)*cad/86400.
        u=abs((t[:,None]+dt-r['epoch_bjd']+.5*p)%p-.5*p)*24.
        f=seed.normal(0.,1650.,len(t))-5100.*np.clip(.5+(.5*h-u)/(.18*h),0.,1.).mean(axis=1)
        y=1.+sign*f*1.e-6;b=setup(t,y,1.+.93*sign*f*1.e-6)
        events.extend(ffi_segment(b,m,[r],a))
    vals=outcome(a['sim'])
    out=report(r,events,vals[0],rank(vals[0],vals[1:]),vals[1:],226)
    print(sign,cad,out['status'],out['n'],round(out['z'],2),round(out['depth']),round(out['bonf_p'],5),flush=True)
    return out
def selftest():
    for cad in (1800,600,200):
        d=synthetic(1,cad);f=synthetic(-1,cad)
        assert abs(d['z']-f['z'])<.1 and d['z']>=7. and .70<d['depth_ratio']<1.35
    tg=np.arange(2458450.,2458454.,1./720.)
    prior=[dict(period=2.,time0bt=1450.5,duration=1.5)]
    keep=clip_prior(tg,prior)
    assert 230<sum(~keep)<350 and not any(keep[abs(tg-2458451.5)<.02])
def lock():
    if REG.exists()or ER.exists()or ET.exists():raise FileExistsError('cannot regenerate once sealed')
    verify(OLD);selftest()
    add='me_more.py me_heads.py mx_plan.py mx_tess.py mx_filter.py mx_registration.py me_replay.py'.split()
    add+=[str(EX/f)for f in ['inventory.csv','nominal.csv','headers.csv','qlp.txt','forecast.csv','epochs.csv.gz','files.csv','masks.csv','prior.json']]
    add+=[str(TR/f)for f in ['receipt.csv.gz','outcomes.csv','events.csv.gz','family.f8.gz']]
    add+=[str(FZ)]
    details=dict(utc=stamp(),first=OLD,files={p:sha(Path(p).read_bytes())for p in sorted(add)},
        research='Supplementary 60-clock trial after an unsuccessful 166-clock preregistration. New selection uses previously inspected discovery MEarth data, archive indices, and prior metadata. It adds unrelated public TCE hosts and three QLP-only stars previously excluded. These choices were made after observing the first family outcomes. Treat the combined correction as conditional on this adaptive expansion, not a universal false-positive probability.',
        nominal='Original meteorology, discovery sign rules and forecast model. TESS geometry from tess_stars2px, sector start stamp plus 26 d nominal span. Require two predicted visits of adequate precision before gap masks. Reject TCE period ratios within 0.003 of m/n for integers one to six. No new candidate stars or exposures overlap the 42 first prospective targets. The 29 dimmings and 31 brightenings have identical rules.',
        products='Open only those 115 SPOC 120-second products and 8 QLP forecasts plus three QLP LHS 3844 b control sectors specified in files.csv. Co-located sectors from this control have already been used as retrospective 2-minute calibration. No other visits or instruments. QLP file coverage queried via HEAD only. Official readme at https://archive.stsci.edu/hlsps/qlp/hlsp_qlp_tess_ffi_all_tess_v1_readme.txt.',
        timing='All primary BJD TDB window centers, variances and jitter in forecast.csv and epochs.csv.gz. Use only sigma below or equal to 0.70 times FWHM, no timing or duration fit to TESS. Same half-orbit and odd/even diagnostics as original. Apply a mask of plus/minus 0.80 duration around all published TCE primaries and secondaries with the metadata in masks.csv. Record coverage losses. No timing claims for known TCEs.',
        statistic='Same sign rules and gates as original forecast_lock.json. For each distinct QLP observation use DET_FLUX or KSPSAP_FLUX or PDCSAP_FLUX in that order plus SAP_FLUX. 120-s center raster, widened according to Gaussian timing uncertainty. QLP windows cover at least two cadence durations, require two valid samples in center and each flank, and integrate the trapezoid over the actual 200, 600 or 1800 s exposures. The independent archive is the TESS exposure set, not the pair of reductions.',
        controls='Conditional null on the same 65535 synchronized phase rotations per independent sector, amended to include both the previously completed tests and this extension. Compare all new scores against the per-rotation maximum over 226 and require Bonferroni 226 times raw p and combined max p each <=0.01. Re-score the earlier p values against the combined set without changing their original recorded outcomes. No resampling of selected aliases. Brightening controls and nulls do not estimate TRICERATOPS FPP.',
        exclusions='TICs 189576909 (ups And B) and 440109718 (GJ 15 B) have very bright neighbors. Forbid any on-target conclusion without independent localization. EX025, EX034, EX043 are near simple frequency ratios of GJ 15 A b and additionally quarantined. Public raw ExoFOP target file inventories, candidate periods, neighboring RV aliases and Exofinder metadata recorded in prior.json. Full individual file and literature review remain mandatory for any viable result. No validation here.',
        provenance='No earlier pass in the 166-member family. The first forecast_lock.json is also required recursively including its 53 dependencies. Acquisition receipts bind raw downloaded FITS and filtered series separately.')
    put(REG,(json.dumps(details,sort_keys=True,indent=2)+'\n').encode())
    d=sha(REG.read_bytes());guard(d)
    print(REG,d,len(add),sum(Path(f).stat().st_size for f in add))
if __name__=='__main__':lock()
