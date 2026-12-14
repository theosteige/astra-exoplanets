"""Assemble a new discovery-only proposal using static information and old receipts."""
from pathlib import Path
import os,sys,json,gzip,re
from urllib.parse import parse_qs,urlparse
import numpy as np
import pandas as pd
from fill_power import ROOT,OTHER,read,emit,pin,sha,forecasts,LIMITS,SOURCE,BETA
from block19_catalog import A,D
from imaged_access import save
from singlefold_catalog import CONTROL
from relay_plan import newer
PLAN=D/'fill'
OUT=Path('findings/fill')
SCIENCE={'211407372':('366399453',(7,34,45,46)),'212459441':('308212583',(46,)),
    '212560979':('715179',(91,)),'212663784':('2625223',(91,)),
    '212789481':('176964482',(91,)),'212814793':('115080572',(46,))}
PIXELS={(197221381,46):'d8b8e322ba0ec977105f057fff144d6547bc814a9b12e7dc641110b73ada1e13',
        (330621494,46):'59989bf63304c3ff26f006cfa14b798d92c55185828927a41f103862679d07d4',
        (443616612,46):'65c7eb9d05923efc6acc450a50f056666448286030c8fc556a96b24ca5805dbd',
        (152701771,46):'85b69341d0d90bf5f2a7985c40191b3a6f3827e48ede67f314dfcdba418267ea',
        (152701771,91):'d5c9dc412aa7e42ebb88edf6c3fb35ef7c20608c45bab6b2b81ab28c7477dcdd'}
TGLC={'271971130':[ *range(1,14),27,*range(29,38),39],
      '198485881':[14,20,21,26,40,41,47,48,53],'44898913':[4,5,31,32]}
SCOPE='FFI discovery only. Six specified K2 C5 or C6 stars, six early TGLC files and three S91 TESSCut stamps. Older positive controls only.'


def positive(root):
    path=root/'astra-exoplanets/habitable-zone/reports/epic212609826/fields.json'
    cat={a['tic']:a for a in json.loads(path.read_bytes())if a['role']=='control'}
    pixels=[]
    for (t,s),dg in sorted(PIXELS.items()):
        r=json.loads((root/'external_pixels'/str(t)/(str(s)+'.json')).read_bytes())
        assert (r['tic'],r['sector'],r['sha256'])==(t,s,dg)
        k=cat[t]
        assert s in k['sectors']
        xy=parse_qs(urlparse(r['url']).query)
        fields=dict(planet=k['label'],period=k['period'],epoch=k['btjd']+2167.,timing_error_hr=k['err_at_last_hours'],
                    duration=k['duration_hours']/24.,ra=float(xy['ra'][0]),dec=float(xy['dec'][0]),depth=k['depth_ppm'],ref=k['ref'])
        pixels.append(dict(**r,**fields))
    save(PLAN/'pixel_controls.json',pixels)
    idx=root/'ttv/ridge/controls'
    info=json.loads((idx/'index.json').read_bytes())
    q=[]
    for r in info:
        t=r['tic']
        if t not in TGLC:continue
        assert sorted(map(int,r['visits']))==TGLC[t]
        g=str(r['star']['source_id'])
        k=json.loads((idx/(g+'.json')).read_bytes())
        assert set(k['sectors'])==set(r['visits']) and not k['fail']
        for s,v in r['visits'].items():
            m=k['sectors'][s]
            assert m['sha256']==v['sha256']
            q.append(dict(tid=t,dr3=g,sector=int(s),camera=v['camera'],ccd=v['ccd'],sha256=v['sha256'],
                url=m['url'],size=m['size'],first=m['retrieved_utc'],npz=k['extraction_sha256'],
                planet=r['name'],period=r['P'],epoch=r['E']+2167.,duration=r['hours']/24.,
                ra=r['star']['ra'],dec=r['star']['dec']))
    assert len(q)==37
    emit(PLAN/'tglc_controls.csv',pd.DataFrame(q))
    print('Controls',len(pixels),len(q),flush=True)


def earlier(x):
    former=read(D/'singlefold/products.csv')
    older=read(D/'inputs.csv')
    controls=set(map(str,CONTROL))
    members=[]
    for e in sorted(controls|set(SCIENCE)):
        sel=x[x.epic==e]
        c,src=(5,'everest')if e in controls else(int(sel.train.iloc[0]),sel.source.iloc[0])
        role='known'if e in controls else'discovery'
        folder={'everest':'everest_light','everest2':'everest2'}[src]
        f=json.loads((A/folder/f'{e}_{c}.json').read_bytes())
        k=json.loads((A/'train'/f'{e}_c{c}.txt.json').read_bytes())
        assert int(f['epic'])==int(k['epic'])==int(e)and int(f['camp'])==int(k['camp'])==c
        assert c in (5,6)and k['mode']=='train'and (src=='everest'or f['status']=='available')
        a=read(D/src/'receipts.csv')
        v,=a[(a.epic==e)&(a.camp==c)].itertuples()
        assert v.sha256==f['sha256']and v.url==f['url']
        assert k['sha256']==older[(older.epic==e)&(older.code==c)].sha256.item()
        if e!='211407372':
            u,=former[former.epic==e].itertuples()
            assert f['sha256']==u.FCOR and k['sha256']==u.SFF and u.campaign==c
        else:assert e not in set(former.epic)and src=='everest2'
        members.append(dict(epic=e,campaign=c,role=role,source=src,folder=folder,FCOR=f['sha256'],FCOR_npz=f['npz'],
            SFF=k['sha256'],FCOR_prefix=f['url'],SFF_text=k['url'],FCOR_first=f['utc'],SFF_first=k['time']))
    assert len(members)==9
    emit(PLAN/'k2.csv',pd.DataFrame(members))
    pin(PLAN/'known.csv',(D/'relay/known.csv').read_bytes())
    print('K2 receipts',len(members),flush=True)


def static_files():
    for source,section in ((ROOT,'singlefold'),(OTHER,'extension')):
        for name in ('disposition','guards','reservations','projected'):
            content=(source/(name+'.csv')).read_bytes()
            pin(PLAN/section/(name+'.csv.gz'),gzip.compress(content,mtime=0))
        pin(PLAN/section/'audit.json',(source/'audit.json').read_bytes())
    for name in ('static.csv','schedule.json','ten.csv','power.csv.gz','reserve.csv','field_checks.csv',
                 'outerrv.json','availability.csv'):
        pin(PLAN/name,(ROOT/name).read_bytes())
    for name in ('gaia','availability'):
        for f in (ROOT/name).glob('*'):
            assert f.suffix in ('.gz','.json')
            pin(PLAN/name/f.name,f.read_bytes())
    save(PLAN/'model.json',dict(early_noise_beta=BETA,late_noise_weight=.70,k2_calendar=LIMITS,
         k2_source=SOURCE,notes='Late sectors modeled by a 0.70 effective exposure proxy only. No TARS access.',
         contingency='Sector 91 DR125 excludes 3782.64488 to 3786.43377. Sector 88 HTML summary has conflicting dates. Use DR121 PDF.',
         adql='Gaia DR3 and DR4 combined fields. IRSA rejected combined OR cone requests as unsupported, so use one catalog cone per position.'))


def build(root):
    assert not (OUT/'authorized.json').exists()
    catalog=read(ROOT/'static.csv')
    field=pd.read_csv(ROOT/'field_checks.csv',dtype={'epic':str,'dr3':str})
    x=catalog[catalog.epic.isin(SCIENCE)].copy().sort_values('epic').reset_index(drop=True)
    x=x.merge(field[['epic','dr3','verify3','verify2','g3_ruwe','g3_ipd','m2_grade','w2_grade','g3_dmag24','w2_dmag24']],on='epic',validate='1:1')
    assert len(x)==6 and x.clear.all()and x.usable.all()and x.verify3.all()and x.verify2.all()
    assert (x.guard_sep>315.+x['pad']).all()and (x.cross_sep>1400.).all()
    assert x.nearest.fillna(99.).gt(20.).all()and (x.ruwe<=1.12).all()
    assert set(x.external_use)=={'forbidden'}and set(x.later)=={'reserved'}
    assert (x.test==np.where(x.train==5,18,17)).all()
    positive(root);earlier(x)
    static_files()
    details=newer(x,root)
    save(PLAN/'supplementary_guards.json',details)
    q=pd.read_csv(ROOT/'availability.csv',dtype={'epic':str,'tid':str,'dr3':str})
    ts=[]
    for r in x.itertuples():
        t,sectors=SCIENCE[r.epic]
        assert t==r.tid and r.dr3==r.source_id
        z=q[q.epic==r.epic]
        listed=set(map(int,z.coverage.iloc[0].split()))
        assert set(sectors)<=listed
        for s in sorted(listed):
            k=dict(epic=r.epic,tid=t,dr3=r.dr3,sector=s)
            if s not in sectors:
                ts.append(dict(**k,role='reserve',method='none'))
                continue
            v,=z[z.sector==s].itertuples()
            assert v.metadata and v.dr3==r.dr3
            k.update(camera=v.camera,ccd=v.ccd,col=v.col,row=v.row,role='discovery')
            if s<=55:
                assert v.head_status==200 and v.size>20000 and v.url.endswith('.fits')
                k.update(method='TGLC',url=v.url,bytes=int(v.size),ra=r.ra16,dec=r.dec16)
            else:
                assert s==91
                dt=2025.30-2017.50
                ra=r.ra175+dt*r.pmra4/(3.6e6*np.cos(np.deg2rad(r.dec175)))
                dec=r.dec175+dt*r.pmdec4/3.6e6
                url=f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra:.8f}&dec={dec:.8f}&x=7&y=7&units=px&sector=91'
                k.update(method='TESSCut',url=url,ra=ra,dec=dec)
            ts.append(k)
    v=pd.DataFrame(ts)
    assert (v.method=='TGLC').sum()==6 and (v.method=='TESSCut').sum()==3
    x['registration']='discovery'
    x['all_nonlisted']='reserved'
    fields='epic tid Gaia dr3 tm_name source_id ra16 dec16 pmra pmdec ra175 dec175 pmra4 pmdec4 G mag tm t mass r lum prv prg pmg pem dur_h blend nearest guard_sep cross_sep ruwe ipd g3_ruwe g3_ipd plx eplx Kmag Jmag train test origin source registration all_nonlisted'.split()
    emit(PLAN/'sample.csv',x[fields])
    emit(PLAN/'tess.csv',v)
    restricted=pd.DataFrame([s for r in x.itertuples()for s in forecasts(r)
                             if s['scope']==('late'if SCIENCE[r.epic][1]==(91,)else'tglc')])
    assert len(restricted)==12 and all(tuple(map(int,a.stage.split()))==SCIENCE[a.epic][1]for a in restricted.itertuples())
    emit(PLAN/'sensitivity.csv',restricted)
    print('Allocated',len(x),v.role.value_counts().to_dict())
    print(restricted[['epic','regime','rocky','mid','small','single_k_small','pure_pair_small']].round(4).to_string(index=False))
    for name in ('sample.csv','tess.csv','k2.csv'):print(name,sha((PLAN/name).read_bytes()))


if __name__=='__main__':build(Path(sys.argv[1]))
