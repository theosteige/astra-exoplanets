"""Project observing labels and freeze the exact download roster before any data access."""
from tt_ground_metadata import *
def select(r):
    f=r['fname'];reason='';k=r['id']
    if k=='TT064'and r['ftoi']!='TOI 270.01':reason='other planet on control'
    elif re.search('TIC332477928',f,re.I):reason='distinct neighboring TIC 332477928'
    elif re.search('note|comment|report|readme|results|neigh|NEB|_near_',f,re.I):reason='non-curve or comparison file'
    elif r['potentially_unblinding']=='1':
        role=next(q['role']for q in read(G/'redactions.csv')if q['fid']==r['fid'])
        if role!='curve':reason=role
    elif r['fext']=='txt' and not re.search('data|measure|_LC[.]',f,re.I):reason='text without curve label'
    site=r['tstel']or'unspecified';flt=r['tsfilt']or'unknown'
    m=re.search(r'(20[0-9]{6})_([a-zA-Z0-9.-]+)_([a-zA-Z0-9]+)',f)
    if m:site=m.group(2);flt=m.group(3)
    elif 'P-sh'in f:site='P-sh';flt=f[-5]
    skey=re.sub(r'[^a-z0-9]','',site.lower())
    if skey.startswith('lco'):skey=skey[:7]
    return dict(**r,select=int(not bool(reason)),exclusion=reason,site=skey,filter=flt.lower())
def run():
    check_forecast()
    if (G/'second.json').exists():raise FileExistsError('sealed')
    rows=[select(r)for r in read(G/'files.csv')];write(G/'roster.csv',rows)
    assert len({r['fid']for r in rows})==len(rows)
    print('retained',Counter((r['id'],r['fext'])for r in rows if r['select']),'out',Counter(r['exclusion']for r in rows if not r['select']))
    for i in IDS:print(i,Counter((r['site'],r['filter'])for r in rows if r['id']==i and r['select']))
if __name__=='__main__':run()
