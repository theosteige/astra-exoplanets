"""Replay preflight identities directly from dates and roster, with no measurement fields."""
from nv_base import *
HX=Path('hires25');Q=HX/'D';DS='a50d9814fae2ffa27f94d1f41317e657c572705408b92e2b21a81771818796fb'
def confirm():
    p=Q/'clearance.json';info=json.loads(p.read_bytes());alloc=HX/'allocation.json'
    if dig(alloc)!=DS or info['allocation']!=DS:raise ValueError('allocation')
    roster=read(HX/'roster.csv');D=[r for r in roster if r['arm']=='D'];T=[r for r in roster if r['arm']=='T']
    if len(D)!=234 or len(T)!=77:raise ValueError('count')
    for d in D:
        if any(r['id']==d['id']and (r['night']==d['night']or abs(num(r['jd'])-num(d['jd']))<=.6)for r in T):raise ValueError('time reuse')
    allowed=Counter((r['id'],r['source'],r['uid'],round(float(r['jd']),6))for r in D)
    entries=Counter();files=info['files']
    for name,h in files.items():
        f=Path(name)
        if f.parent!=Q/'preflight' or dig(f)!=h:raise ValueError('file')
        if not name.endswith(('.csv','.csv.gz')):continue
        rec=json.loads(f.with_suffix('.json').read_bytes())
        if rec['stage']!='preflight'or rec['output']!=h or rec['lock']!=DS:raise ValueError('preflight')
        for x in read(f):
            if 'Name'in x:
                k={'GJ3470':'h0517','HIP1532':'h0572'}[x['Name']]
                if set(x)!=set('recno Name BJD MJD ExpTime koaid'.split()):raise ValueError('field')
                entries[k,'new25',x['recno'],round(float(x['BJD']),6)]+=1
            elif 'Target'in x:
                k={'GJ3470':'h0517','GJ1008':'h0572'}[x['Target']]
                if set(x)!=set('id recno Target BJD ExpTime RAJ2000 DEJ2000'.split())or x['id']!=k:raise ValueError('field')
                entries[k,'rvbank',x['recno'],round(float(x['BJD']),6)]+=1
            else:
                if set(x)!=set('id target_catname instrument_name spectrum_id rjd texp ra_deg dec_deg'.split())or x['id']!='h0572'or x['target_catname']!='BD-10 47'or not x['instrument_name'].startswith('ESPRESSO'):raise ValueError('field')
                entries['h0572','daceB',x['spectrum_id'],round(float(x['rjd'])+2400000.,6)]+=1
    if entries!=allowed or sum(entries.values())!=234 or len(entries)!=212:raise ValueError('discovery cohort')
    print('PASS',dig(p),len(files),len(entries),sum(entries.values()),'blocked',len(T))
if __name__=='__main__':confirm()
