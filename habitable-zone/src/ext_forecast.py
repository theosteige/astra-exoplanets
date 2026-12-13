"""Register, verify and replay K2 predictions against untouched TESS imaging."""
from ext_score import *
from ext_measure import one
from ext_tess_pixels import TOP,RAW,PAPER,Path,file_sha,digest,attest,now,read
import re,datetime,sys
PLAN=HERE/'registration.json'
SEAL=PLAN.with_suffix('.sha256')
RESULT=HERE/'result.json'
INPUTS=HERE/'target_receipts.json'
TOOLS='astrometric_field cut_train ext_forecast ext_injection ext_measure ext_score ext_tess_pixels find footprint get_lc harmonics hybrid_design hybrid_ffi k2_fields known_fields mixed_review mixed_search profile_events public_records review select_stars whiten'.split()
HASHES={'all':'0646b6bbfd7449af7ffef3540ab96a60ed80e32bcbb0373b35f4a7a4d8940764',
  'guard1':'2d28fdb939aadc026d22a6964369f5ab156ba0ce52401f922ecd15544aea03f6',
  'guard2':'3640bcad4753d24308fd11ef1bdc14ace45f7646c0b655cdd968c0a10a5ce591'}
def emit(a):return (json.dumps(a,indent=2,allow_nan=False)+'\n').encode()
def science():return [r for r in jobs()if r['role']=='reserved']
def confirm():
    if not __debug__:raise RuntimeError('Python -O disables consistency checks.')
    assert [q['tic']for q in science()]==[TIC,TIC] and [q['sector']for q in science()]==[46,91]
    assert all(file_sha(OFFSETS[k])==h for k,h in HASHES.items())
    assert file_sha(PRED.parent.parent/'c17/result.json')=='82b26d45c35a7e1beca92434993d0a6e7ec7d63b41b1948e5da86b39b1bb1d4f'
    assert set(OBS).isdisjoint([TIC])
def evidence(r):
    sec=r['sector'];i=r['camera'];j=r['ccd']
    meta=json.loads((HERE/f'ffi{sec}.sh.meta').read_bytes())
    p=Path('refs/k2ext')/f'ffi{sec}.sh'
    assert file_sha(p)==meta['sha256']
    stamps=set(re.findall(rb'tess(\d{13})-s%04d-%d-%d-'%(sec,i,j),p.read_bytes()))
    dt=datetime.datetime;zone=datetime.timezone.utc
    times=np.array(sorted(dt.strptime(x.decode(),'%Y%j%H%M%S').replace(tzinfo=zone).timestamp()/86400.+2440587.5-2457000. for x in stamps))
    assert len(times)=={46:3707,91:9983}[sec]
    records=[]
    for k in range(120,210):
        c=predict(posterior(),k)
        center=np.median(c)
        if not times[0]-1.<center<times[-1]+1.:continue
        row={name:np.quantile(predict(posterior(name),k),[.025,.16,.5,.84,.975]).tolist()for name in OFFSETS}
        records.append(dict(cycle=k,filename_dates_within_0p03d=int(sum(abs(times-center)<.03)),predicted_btjd=row))
    return dict(sector=sec,file_count=len(times),filename_start_utc_jd_minus_2457000=[times[0],times[-1]],events=records)
def freeze():
    confirm()
    assert not PLAN.exists()and not SEAL.exists()and not RESULT.exists()and not INPUTS.exists()
    assert not (RAW/str(TIC)).exists()
    files=[TOP/'src'/(n+'.py')for n in TOOLS]+list(OFFSETS.values())
    files.extend(sorted((PAPER/'fields').glob('*')))
    files.extend([PAPER/'fields.json',PAPER/'catalogue_check.json',PAPER/'public_repositories.json',
                  PRED.parent.parent/'c17/result.json',PRED.parent/'camera/reset_stress.csv'])
    files.extend(HERE/n for n in ['geometry.json','prf.json','control_receipts.json','control_photometry.json',
        'controls.csv','high.csv','controls.csv.meta','high.csv.meta','ffi46.sh.meta','ffi91.sh.meta','protocol.md',
        'injection.csv','benchmarks.json'])
    data=dict(epic=212609826,tic=TIC,gaia='3623596635563322112',utc=now(),
        time_standard='BJD_TDB minus 2457000. Posterior epoch_bkjd minus 2167 plus cycle times period_d.',
        prediction_levels=[.025,.16,.50,.84,.975],jobs=science(),windows=[evidence(r)for r in science()],
        withheld=['TESS S46 all target images','TESS S91 all target images','other external epoch photometry and spectroscopy reserved separately'],
        files={p.relative_to(TOP).as_posix():file_sha(p)for p in files})
    save(PLAN,emit(data));save(SEAL,(file_sha(PLAN)+'  '+PLAN.name+'\n').encode())
    verify()
    print(data['utc'],file_sha(PLAN),len(data['files']),flush=True)
    for r in data['windows']:
        print(r['sector'],[(a['cycle'],a['filename_dates_within_0p03d'],np.round(a['predicted_btjd']['all'],6).tolist())for a in r['events']])
def verify():
    confirm()
    assert file_sha(PLAN)==SEAL.read_text().split()[0]
    a=json.loads(PLAN.read_bytes())
    for name,h in a['files'].items():assert file_sha(TOP/name)==h,name
    assert a['jobs']==science()
    return a
def assess(row):
    p=row['primary'];null=row['controls'].get('uniform',{});s=row['sensitivity']
    enough=p['n']>=2 and null.get('n',0)>=250
    if not enough:return dict(outcome='insufficient coverage',enough=False)
    checks=dict(signed=p['z']>=3.0,phase_rank=null['p']<=.005,predictive=p['predictive_ln_ratio']>=2.0,
        concordance=p['positive']>=2 and p['leave_out']>0.,compatible=abs(p['scale']-1.)<=3.*np.hypot(.25,p['error']),
        same_sign=all(s[key].get('z',0.)>0. for key in ['guard1','guard2','static','small']))
    return dict(outcome='recovered'if all(checks.values())else 'miss',enough=True,checks={k:bool(v)for k,v in checks.items()})
def analyze():
    a=verify();x,=[x for x in fields()if x['tic']==TIC]
    old=json.loads(INPUTS.read_bytes())if INPUTS.is_file()else None
    curves={};photos=[];receipts=[]
    for j,r in enumerate(a['jobs']):
        v,s,g=one(r,old[j]if old else None)
        assert g['started']>a['utc']
        curves[r['sector']]=v;photos.append(s);receipts.append(g)
    if not old:save(INPUTS,emit(receipts))
    points=[];row,shifts=testing(x,curves,Clock(posterior()),points=points)
    for name in ['guard1','guard2']:
        row['sensitivity'][name]=trial(Clock(posterior(name)),curves,detail=True)
    result=dict(**row,decision=assess(row),registration_sha256=file_sha(PLAN),receipts_sha256=file_sha(INPUTS))
    print('PRIMARY',row['primary'],flush=True)
    print('SHIFTS',row['controls'],flush=True)
    print('CHECKS',{k:v.get('z')for k,v in row['sensitivity'].items()},flush=True)
    print('DECISION',result['decision'],flush=True)
    def same(a,b):
        if isinstance(a,dict):
            assert a.keys()==b.keys()
            for k in a:same(a[k],b[k])
        elif isinstance(a,list):
            for x,y in zip(a,b,strict=True):same(x,y)
        elif isinstance(a,float):np.testing.assert_allclose(a,b,rtol=3.e-5,atol=2.e-5)
        else:assert a==b
    if RESULT.is_file():
        same(json.loads(RESULT.read_bytes()),result)
        for name,df in [('points.csv',pd.DataFrame(points)),('phase_controls.csv',shifts)]:
            pd.testing.assert_frame_equal(pd.read_csv(HERE/name),df,check_exact=False,rtol=3.e-5,atol=2.e-5)
        print('Replay verified',file_sha(RESULT))
    else:
        save(HERE/'target_photometry.json',emit(photos))
        pd.DataFrame(points).to_csv(HERE/'points.csv',index=False,float_format='%.14g')
        shifts.to_csv(HERE/'phase_controls.csv',index=False,float_format='%.14g')
        save(RESULT,emit(result))
        print('Saved',file_sha(RESULT))
if __name__=='__main__':
    option=sys.argv[1]
    if option=='freeze':freeze()
    elif option=='verify':print(verify()['utc'],file_sha(PLAN))
    elif option=='test':analyze()
    else:raise ValueError(option)
