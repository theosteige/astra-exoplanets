"""Test the independent raw-pixel extraction using the K2 TRICERATOPS model.

'prepare' runs under the photometric interpreter. 'direct' runs under the
validation interpreter. The latter uses tabular inputs from the archived
extraction. No modifications to calc_probs, its scenarios or likelihoods.
"""
from pathlib import Path
import json,sys,hashlib,numpy as np,pandas as pd
from unittest.mock import patch
BASE=Path(__file__).resolve().parents[1]
DIR=BASE/'shape211'
EXP=DIR/'exports'
OUT=BASE/'reports/epic211904757/validation/horne'
DIG='5510dfdfcb4a314f7def861252d6e5ab29020f96981b9a9ba58964185bef9a0c'
def sha(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def verify():
    assert sha(DIR/'SHA256SUMS.txt')==DIG
    for line in (DIR/'SHA256SUMS.txt').read_text().splitlines():
        h,f=line.split(maxsplit=1)
        assert sha(DIR/f)==h,f
    return json.loads((EXP/'triceratops_metadata.json').read_bytes())
def prepare():
    from astropy.io import fits
    sys.path.insert(0,str(DIR/'src'))
    import k2_pixel_engine as eng
    verify()
    for line in (DIR/'INPUT_SHA256.txt').read_text().splitlines():
        h,f=line.split(maxsplit=1)
        assert sha(Path(f))==h,f
    tab={}
    mission=json.loads((OUT.parent/'apertures.json').read_bytes())
    for i,camp in enumerate([5,16,18]):
        hdr=fits.getheader(f'k2/archive/combined/211904757/tpf_{camp}.fits.gz',ext=1)
        cd=eng.load_campaign(camp,root_dir='.',allow_unblind=True)
        def pixels(mask):
            y,x=np.nonzero(mask)
            return np.column_stack([x+int(hdr['1CRV4P']),y+int(hdr['2CRV4P'])]).tolist()
        assert pixels((cd.aperture_mask&2)>0)==mission['apertures'][i]
        coords=pixels(eng._topk_pixel_mask(cd,8))
        assert len(coords)==8
        tab[str(camp)]=coords
    raw=(json.dumps(dict(manifest_sha256=DIG,masks=tab),indent=2)+'\n').encode()
    OUT.mkdir(parents=True,exist_ok=True)
    p=OUT/'masks.json'
    if p.exists():assert p.read_bytes()==raw
    else:p.write_bytes(raw)
    print('Verified inputs and detector coordinates',sha(p),flush=True)
def setup(name):
    import epic211_marginals as engine
    md=verify();engine.prior()
    key,_,extra=name.partition('-')
    kind={'horne':'primary_horne','sap8':'companion_sap','pos':'ablation_pos_nopld'}[key]
    assert extra in ('','no0','no01','flat','no38','125','150','dr4')
    data=pd.read_csv(EXP/f'triceratops_{kind}_folded.csv')
    assert data.flux_err_common.nunique()==1 and data.cycle.nunique()==8 and data.time_d.is_monotonic_increasing
    removed={'no0':[0],'no01':[0,1],'no38':[38]}.get(extra,[])
    data=data[~data.cycle.isin(removed)]
    star,mask=engine.source(None)
    if key!='pos':
        h=json.loads((OUT/'masks.json').read_bytes())
        assert h['manifest_sha256']==DIG
        mask=[np.asarray(h['masks'][str(k)])for k in (5,16,18)]
    if extra=='dr4':star.stars.loc[0,['mass','rad','Teff','plx']]=engine.SETTINGS['dr4']['star']
    star.calc_depths(tdepth=.001,all_ap_pixels=mask,dilution_corrected=True)
    assert star.stars.iloc[1:].fluxratio.max()<.0003
    ef=md['ephemeris_ref']
    s=data.flux_err_common.iloc[0]*{'125':1.25,'150':1.50}.get(extra,1.)
    kw=dict(time=data.time_d.to_numpy(),flux_0=data.flux.to_numpy(),flux_err_0=s,
            P_orb=ef['period_d'],exptime=ef['exptime_k2_d'],parallel=False,
            nsamples=20,drop_scenario=[],flatpriors=extra=='flat',verbose=0,
            contrast_curve_file=str(engine.OUTC/'primary.csv'),filt='Vis')
    print('K2',name,len(data),float(s),star.stars.fluxratio.to_numpy(),flush=True)
    return star,kw
def standalone(names,n=16,start=8360,N=200000):
    import epic211_marginals as m
    import epic211_direct as direct
    with patch.object(m,'setup_variant',setup):
        for name in names:
            direct.main('joint',name,n,start,N,'ukirt')
def summary():
    from epic211_odds import pooled
    rows=[]
    for path in sorted((OUT.parent/'direct').glob('raw_joint_*_ukirt_8360_200000.csv')):
        g=pd.read_csv(path)
        if len(g)<2:continue
        assert all(x==sha(OUT.parent/'direct/orbits.csv.gz')for x in g.orbit_table)
        rows.append(dict(name=path.name.split('_')[2],sha256=sha(path),**pooled(g,True)))
    df=pd.DataFrame(rows)
    df.to_csv(OUT/'summary.csv',index=False,float_format='%.12g')
    print(df[['name','FPP','jk_se','NFPP','STP','EBx2P','BEBx2P','BEB','BTP']].round(6).to_string(index=False))
if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare()
    elif sys.argv[1]=='summary':summary()
    elif sys.argv[1]=='check':
        for name in sys.argv[2].split(','):setup(name)
    else:
        assert sys.argv[1]=='direct'
        standalone(sys.argv[2].split(','),int(sys.argv[3]))
