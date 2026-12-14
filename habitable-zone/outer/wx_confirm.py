"""Independently audit the projection bounds and sky selections before the dedicated release."""
from nv_base import *
R=Path('wolf/receipt');MAN='3f7082f091d58f40c6cf98dff83d7cec6d2a7f984671d432cd12aa8c8f132545'
def confirm():
    report=R/'clearance.json';d=json.loads(report.read_bytes());active=Path('wolf/forecast.json')
    if d['forecast']!=MAN or dig(active)!=MAN:raise ValueError('seal')
    allowed={int(x['recno']):(x['Star'],float(x['bjd']))for x in read('uves/uv_mask.csv.gz')if x['reserve']=='1'and x['Star']in ('GL433','HIP104432')}
    received={};identifiers={}
    for name,h in sorted(d['files'].items()):
        p=Path(name)
        if p.parent!=R/'preflight'or dig(p)!=h:raise ValueError('metadata')
        if not name.endswith('.csv'):continue
        j=json.loads(p.with_suffix('.json').read_text())
        if j['lock']!=MAN or j['output']!=h or j['role']!='preflight':raise ValueError('name')
        for q in read(p):
            if set(q)!={'recno','Star','BJD'}:raise ValueError('unauthorized fields')
            n=int(q['recno']);b=float(q['BJD']);key=q['Star']
            if n in received:raise ValueError('repeated')
            received[n]=(key,b);identifiers[n]=dict(name=key,time=b)
    if len(received)!=264 or received!=allowed:raise ValueError('inventory')
    if {120,121,122,126,127,128,873,874,875}&set(received):raise ValueError('exclusion')
    print('PASS',dig(report),len(d['files']),len(received),Counter(x[0]for x in received.values()))
if __name__=='__main__':confirm()
