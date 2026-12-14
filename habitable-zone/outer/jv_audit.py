"""Verify registration, timing provenance, public contrast and SPIRou receipts."""
from jv_redact import *
def audit():
    dr,hn,h,idx=opened(LOCK);receipt=json.loads((OBS/'receipt.json').read_bytes())
    copy=OBS/'headers.jsonl.gz'
    if not copy.exists()or dig(copy)!=receipt['packed']or 'raw_digest'not in receipt:raise ValueError('route projection')
    if len(receipt['raw_digest'])!=64 or not re.fullmatch('[0-9a-f]{64}',receipt['raw_digest']):raise ValueError('origin digest shape')
    b,entries=stable(h)
    if sha(b)!=receipt['digest']or read(OBS/'ids.csv.gz')!=[{k:str(v)for k,v in row.items()}for row in entries]:raise ValueError('retrieval ledger')
    details=[]
    times=np.array([num(x['bjd'])for x in read(JV/'withheld.csv')])
    for x in h:
        row=idx[x['key']];sample=x.get('data',{});success='data'in x
        if success:
            a=x['attempts'][-1]
            if a['status']not in (200,206)or a.get('n',0)<x['header_end']or a['n']>a['limit']or len(a['sha256'])!=64:raise ValueError('range')
            if any(e['status']==206 and not e['content_range'].startswith('bytes 0-')for e in x['access']):raise ValueError('range start')
        t=num(sample.get('BJD'))
        details.append(dict(key=x['key'],star=row['star'],night=row['night'],mjd=row['mjd'],BJD=t,release_gap=min(abs(t-times))if np.isfinite(t)else '',
                       status='OK'if success else x.get('error','unknown'),n=sum(z.get('n',0)for z in x['attempts']),VERSION=sample.get('VERSION',''),DPRTYPE=sample.get('DPRTYPE','')))
    if any(x['release_gap']!=''and x['release_gap']<=1.01 for x in details):raise ValueError('IR date intersection')
    blocked=read(JV/'withheld.csv');potential=[num(u['bjd'])for u in blocked if u['role']=='possible-test']
    for rows,key in [(dr,'bjd'),(hn,'BJD')]:
        if np.min(abs(np.array(potential)[:,None]-np.array([num(q[key])for q in rows])))<=1.01:raise ValueError('optical match')
    robo=json.loads((OBS/'RoboAO.json').read_bytes())
    if robo['url']!=CONTRAST or robo['seal']!=LOCK or robo['digest']!=dig(OBS/'RoboAO.txt'):raise ValueError('imaging')
    curve=np.loadtxt(OBS/'RoboAO.txt')
    if curve.shape[1]!=2 or np.any(np.diff(curve[:,0])<=0):raise ValueError('contrast format')
    print('PASS',len(dr),'DR1',len(hn),'HARPS-N',len(h),'IR',Counter(x['status']for x in details),sum(x['n']for x in details),'bounded bytes',len(curve),'contrast points',len(potential),'sealed eligible test dates')
    return details
if __name__=='__main__':
    log=audit();print('Nights',Counter(a[0]for a in set((x['star'],x['night'])for x in log)))
