"""Previously downloaded full machine-readable source. Inspect metadata and source code, never velocity payload."""
from hw_dates import *
from sj_dates import angle
def evidence():
    m=HW/'history_extra.json'
    if m.exists():raise ValueError('recorded')
    f=H/'data/focused/72748794/harada_2025.mrt.gz'
    log=Path(str(f)+'.json')
    a=json.loads(log.read_bytes())
    if a['sha256']!='bc60be32cdbab7b27bdb682ad847c41480d8c91dc174af246e764bbb809358fa':raise ValueError('receipt')
    scan=[]
    for name,patt in [('hd14412_arch.py','ajae0b62t5_mrt.txt'),('hd14412_harada.py',"[l for l in f if l[:7].strip()==hd]")]:
        p=H/'src'/name
        if patt not in p.read_text():raise ValueError('missing receipt')
        scan.append(dict(script=name,digest=dig(p),verified=patt))
    p=Path('../ttv/relay/proposal.csv')
    ra,dec=np.array([[num(r['ra']),num(r['dec'])]for r in read(p)]).T
    guards=[dict(star=x['hostname'],minsep=min(float(np.min(angle(x,ra,dec,yr)))for yr in [1991.25,2000,2007,2016,2022,2027]))for x in read(HW/'stars.csv')]
    if min(r['minsep']for r in guards)<400:raise ValueError('new overlap')
    jwrite(m,dict(utc=now(),table=str(f.relative_to(H)),bytes_metadata=f.stat().st_size,receipt=a,receipt_sha=dig(log),prior_code=scan,old_target='14412',new_target='136352',role='all-source download disqualifies overlapping independent dates even though prior analysis filtered HD14412',relay=dict(file='ttv/relay/proposal.csv',digest=dig(p),n=len(ra),guard=guards)))
    print(len(ra),len(guards),min(r['minsep']for r in guards))
if __name__=='__main__':evidence()
