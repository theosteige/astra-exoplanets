"""Claim-only public prior screen. No file attachments, exposure tables or spectra."""
from co_known import *
import tt_public,tt_reports
TIC=['425935521','409891396','422478973','254147274','261136679']
def run():
    base=C/'public';base.mkdir(exist_ok=True)
    p=base/'claims.json';meta=json.loads(p.read_bytes())if p.exists()else {}
    z=read(C/'known.csv.gz')
    for a,k in zip(shortlist(),TIC):
        h=a['target_name']
        if h in meta:continue
        if k in TIC[:2]:
            raw=read(C/('small/0.csv'if h=='HD190248'else 'small/8.csv'))
            assert any(x['target_name']==h and x['TIC']==k and num(x['sep'])<55. for x in raw)
        else:assert any(norm(x['hd_name'])==h and x['tic_id']=='TIC '+k for x in z)
        try:d=tt_public.project(k)
        except Exception as e:print(h,type(e).__name__,flush=True);continue
        meta[h]=d;jwrite(p,meta)
        print(h,k,d['source'],d['tois'],d['ctois'],[x['per']for x in d['planet_parameters']][:8],flush=True)
        time.sleep(1.25)
    names=[]
    for h,k in zip(NAMES,TIC):
        s={h,*meta.get(h,{}).get('host','').split(', ')}
        names.extend(dict(tic=k,name=n)for n in sorted(s)if n)
    write(base/'objects.csv',names)
    tt_reports.V=base
    if not(base/'reports.json').exists():tt_reports.run()
if __name__=='__main__':run()
