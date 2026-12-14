"""Static sector-level allocation for LHS 3154 and a recovery control. No new observations."""
from ll_coverage import *
CTRL=102734241
SEQ={24:'D',25:'D',51:'T1',78:'T2'}
ANCHOR=(14,41,54,55,74,75,81,82)
def selection():
    confirm()
    z=json.loads((L/'lhs.json').read_bytes());mast=json.loads((L/'mast.json').read_bytes())
    a={int(s['sector']):s for s in mast['geometry']}
    if set(a)!=set(SEQ)or {s['sector']for s in z['sectors']}!=set(SEQ):raise ValueError('coverage')
    out=[]
    for k,role in SEQ.items():
        t=a[k];rel=next(x['release']for x in z['sectors']if x['sector']==k)
        out.append(dict(tic=HOST,name='LHS 3154',role=role,sector=k,camera=int(t['camera']),ccd=int(t['ccd']),release=rel,raw_hash='',url=''))
    ctl=next(r for r in read('control_corrected_summary.csv')if int(r['tic'])==CTRL)
    plans={int(r['sector']):r for r in read('split.csv')if int(r['tic'])==CTRL}
    receipt={int(r['sector']):r for r in read('cache_review.csv.gz')if int(r['tic'])==CTRL}
    if set(plans)!=set(ANCHOR)or set(receipt)!=set(ANCHOR):raise ValueError('control')
    for k in ANCHOR:
        p=plans[k];r=receipt[k];f=Path('observations')/str(CTRL)/('%03d.json'%k)
        q=json.loads(f.read_bytes())
        if p['role']!='discovery'or p['method']!='2min'or p['discovery']!='True'or q['tic']!=CTRL or q['sector']!=k or r['raw']!=q['sha256']or r['archive']!=q['url']:raise ValueError('cache')
        out.append(dict(tic=CTRL,name=ctl['host'],role='control',sector=k,camera=p['camera'],ccd=p['ccd'],release=int(p['file'].split('-')[-2]),raw_hash=q['sha256'],url=q['url']))
    return out,ctl
def save():
    a,b=selection();write(L/'roles.csv',a);jwrite(L/'control.json',b)
    print(len(a),'roles',Counter(t['role']for t in a))
if __name__=='__main__':save()
