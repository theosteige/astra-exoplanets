"""Recover TOI-5789 full-JD values despite the BJD−2450000 metadata label."""
from qr_times import *
CODE='a7b0f9925f4698e37ecf3654e20f6a06b577cd430063c7bcdf32d9327a968fcf'
def actual(r):
    return dict(r,offset='0') if r['id']=='q04' else r
def main():
    r=authorized(CODE)[4]
    assert r['host']=='TOI-5789'and r['id']=='q04'and r['offset']=='2450000'
    dest=Q/'dates'/'q04_fulljd.csv'
    if dest.exists() or (Q/'allocation.json').exists():raise FileExistsError
    fail=json.loads((Q/'dates'/'q04.json').read_bytes())
    assert fail.get('status')==200 and fail.get('failure')=='ValueError'
    p={'-source':r['path'],'-out':r['fields'],'-out.max':str(int(r['expected'])+1)}
    d,b=get(BASE,p,45)
    assert d.get('status')==200 and d['url']==fail['url']
    try:check(r,b)
    except ValueError as exc:
        if str(exc)!='epoch scale':raise
    else:raise ValueError('unexpected scale change')
    a=check(actual(r),b)
    assert all(2460073<num(x['time_jd'])<2460644 for x in a)
    write(dest,a)
    jwrite(dest.with_suffix('.json'),dict(d,lock=CODE,extracted=dig(dest),catalog_offset=2450000,used_offset=0,comment='Same date-only request. Full JDs returned despite reduced-JD label.'))
    print(r['host'],len(a))
if __name__=='__main__':main()
