"""Recover QLP gaps only for allocated discovery sectors using public TESS-SPOC and TGLC."""
from ch_fetch import roster, C as K, RAW, tess_base, get_one, now, check_space, put
from acquire import session
from ch_inventory import write,read
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
from pathlib import Path
from collections import Counter
import json
import tglc
tglc.ROOT=RAW/'tglc'
def missing():
    for t,s in roster()[3]:
        p=tess_base(t,s)
        if p.with_suffix('.absent').exists()and not p.exists():yield t,s
def fetch(pair):
    t,s=pair; r=roster()[3][t,s];h=dict(roster()[0][t]);h['gaia']=next(x['gaia']for x in read(K/'aliases.csv')if int(x['tic'])==t)
    assert r['role']=='discovery'
    check_space()
    row=dict(tic=t,sector=s,spoc='absent',tglc='not_queried',spoc_url='')
    tid=f'{t:016d}'
    stem=f'https://archive.stsci.edu/hlsps/tess-spoc/s{s:04d}/target/'+'/'.join(tid[i:i+4]for i in (0,4,8,12))+'/'
    url=stem+f'hlsp_tess-spoc_tess_phot_{tid}-s{s:04d}_tess_v1_lc.fits'
    try:
        p=session().head(url,timeout=(9,18));row['spoc']=str(p.status_code)
        if p.ok:
            x=SimpleNamespace(tic=t,sector=s,file=url,method='spoc_ffi',role='discovery',discovery=True)
            row['spoc_url']=url
            row['spoc']=get_one(x,RAW/'spoc')
            if row['spoc']in ('ok','cached'):return row
    except Exception as err:row['spoc']=str(err)[:80]
    if s<=55 and h['gaia'].isdigit() and r['camera'] and r['ccd']:
        row['tglc']=tglc.getone(dict(tic=t,sector=s,gaia=h['gaia'],cam=r['camera'],ccd=r['ccd'],ra=h['ra'],dec=h['dec']))
    return row
def main():
    assert not (K/'prospective/freeze.json').exists()
    targets=list(missing());rows=[];counts=Counter()
    with ThreadPoolExecutor(1)as pool:
        for row in pool.map(fetch,targets):
            rows.append(row)
            counts[row['spoc'],row['tglc']]+=1
            if len(rows)%10==0 or len(rows)==len(targets):print(now(),len(rows),dict(counts),flush=True)
    if rows:write('supplement.csv',rows)
if __name__=='__main__':main()
