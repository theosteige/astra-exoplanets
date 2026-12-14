"""Supplementary geometry, bibliographic and IR-only availability receipts."""
from xg_meta import *
from ih_prior import xy,sep
def assemble():
    live()
    extra=X/'audit';extra.mkdir(exist_ok=True)
    for tic in ACTIVE:
        p=Path('../astra-exoplanets/habitable-zone/provenance/scix')/f'rv6_{tic}.json'
        if not p.exists()or json.loads(p.read_bytes()).get('count')is None:raise ValueError('SciX')
        (extra/p.name).write_bytes(p.read_bytes())
    k2=Path('../k2/tmp/fill/ten.csv')
    if dig(k2)!='9f6a1608f99dd00f7088492d5f0750812aba573b5679df6ccf6a4614482d4c48':raise ValueError('additional K2')
    a=pd.read_csv(k2);b=pd.read_csv(X/'identity.csv')
    def direction(t):return xy(t.ra16.values,t.dec16.values,t.pmra.values,t.pmdec.values,years=[1997.,2000.,2010.,2016.,2018.,2020.,2023.,2025.,2028.])
    distance=float(min(np.min(sep(u,v))for u in direction(a)for v in direction(b)))
    if distance<400.:raise ValueError('K2')
    jwrite(extra/'k2.json',dict(file=str(k2),sha256=dig(k2),n=len(a),minimum=distance))
    programs=[]
    for name,keys,field in [
        ('infr/observed.csv','tic old_tess JWST_visits Spitzer_visits JWST_files Spitzer_files','tic'),
        ('spirou/prior_positions.csv','target_name n_obs span_d ra_deg dec_deg n_carm_rv','target_name'),
        ('pfs/count.csv','id host n primary fresh nights span inst','host'),
        ('nirps/checked.csv','target_name n nights span tic matched cool prior campaign block','tic'),
        ('quiet/counts.csv','host id inst records nights min_match fresh n span','host')]:
        p=Path(name);rows=[]
        for t in read(p):
            if t.get(field,'')in list(map(str,ACTIVE))+['Gl317','Wolf 1069','GJ 687','Gl687','GJ317','GJ 317']:
                rows.append({k:t[k]for k in keys.split()if k in t})
        programs.append(dict(file=name,sha256=dig(p),rows=rows))
    jwrite(extra/'historic.json',programs)
    ir=programs[0]['rows'];assert len(ir)==3 and all(t['old_tess']==''and int(t['Spitzer_files'])+int(t['JWST_files'])==0 for t in ir)
    path=H/'results/nearby.csv'
    old=pd.read_csv(path,usecols=['tic','harps_name','harps_sep','cls_name','cls_sep'])
    matches=[]
    for name in ('GL687','GL317'):
        for field in ('harps','cls'):
            values=old.loc[old[field+'_name'].str.upper().str.replace(' ','',regex=False)==name,field+'_sep']
            if len(values):matches.append(dict(field=field,label=name,n=len(values),nearest=values.min()))
    assert not (set(old.tic)&set(ACTIVE)) and all(t['nearest']>400. for t in matches)
    jwrite(extra/'nearby.json',dict(source=dig(path),matches=matches))
    print('additional K2 clearance',distance,'infrared',len(ir),'nearby',matches)
if __name__=='__main__':assemble()
