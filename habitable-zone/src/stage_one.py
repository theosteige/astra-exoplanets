"""Freeze top candidates without opening uninspected photometry or modifying the discovery split."""
import csv,gzip,json,sys,datetime,hashlib
from pathlib import Path
def hashf(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
root=Path(__file__).resolve().parents[1]
def select(tics,folder):
    out=root/'reports'/folder;out.mkdir(exist_ok=True,parents=True)
    dest=out/'triggers.json'
    if dest.exists():raise FileExistsError(dest)
    records=[]
    parent=Path('survey')
    with (parent/'ranking.csv').open()as f:
        ranked=list(csv.DictReader(f))
    with gzip.open(parent/'hybrid/stars.csv.gz','rt')as f:
        hg={int(v['tic']):v for v in csv.DictReader(f)if int(v['tic'])in tics}
    for tic in tics:
        r=next(v for v in ranked if int(v['tic'])==tic and v['sign']=='1')
        p=Path('scan')/f'{tic}.csv.gz'
        with gzip.open(p,'rt')as f:
            pool=list(csv.DictReader(f))
        ant=max((x for x in pool if int(x['sign'])==-1 and x['kind']==r['kind']),key=lambda x:float(x['score']),default=None)
        def event(u):
            if not u:return None
            return dict(sign=int(u['sign']),period=float(u['P']),btjd=float(u['T']),hours=24.*1.12*float(u['D']),depth_ppm=float(u['depth']),rank=int(u['rank']),score=float(u['score']),z=float(u['z']),kind=u['kind'])
        raw=Path('cache')/f'{tic}.npz'
        assert hashf(raw)==r['raw_sha256']
        h=hg.get(tic,{})
        records.append(dict(tic=tic,selected=event(r),bright=event(ant),rank_rating=float(r['rating']),survey_rp=float(r['rp']),survey_flux=float(r['flux']),two_minute_discovery=sorted(set(map(int,r['visits'].split()))-set(map(int,r['reserve'].split()))),two_minute_reserved=list(map(int,r['reserve'].split())),ffi_discovery=list(map(int,h.get('ffi_train','').split())),ffi_reserved=list(map(int,h.get('ffi_test','').split())),ffi_cache_present=(Path('fullframe')/f'{tic}.npz').exists(),scan_digest=hashf(p),bundle_digest=hashf(raw)))
    freeze=dict(utc=stamp(),design={str(p):hashf(p)for p in [parent/'sample.lock.json',parent/'hybrid/split.json']},ranking_sha256=hashf(parent/'ranking.csv'),trials=records,method='Discovery check only. The primary clock and the strongest same-class brightening fix period, mid-time and a duration 1.12 times the search box. Test a trapezoid with ingress and egress each 14% of T14, allowing a free signed amplitude. No revised ephemeris counts as evidence for this prediction. Main-sector and FFI discovery visits remain discovery, even if unseen. Reserved visits remain sealed pending a separate prespecified test after discovery checks. No observed coverage is guaranteed.')
    dest.write_text(json.dumps(freeze,indent=2)+'\n')
    dest.with_suffix('.sha256').write_text(hashf(dest)+'  triggers.json\n')
    print(freeze['utc'],hashf(dest),[x['tic']for x in records if x['ffi_cache_present']])
if __name__=='__main__':select(list(map(int,sys.argv[2:])),sys.argv[1])
