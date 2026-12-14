"""Alias, Gaia parallax, previous instrument and control provenance checks. No epoch values."""
from op_guard import *
from jr_dates import GUARDS
from sp_positions import pos,dist
from hashlib import sha256
N=Path('neid4')
def make():
    if (A/'time_lock.json').exists()or (A/'check.json').exists():raise ValueError('sealed')
    s,=read(A/'stars.csv')
    idx=int(s['source_id']); col='tic source_id ra16 dec16 pmra pmdec parallax ruwe tmag'.split()
    ident=pq.read_table(H/'data/index/local.parquet',columns=col,filters=[('source_id','=',idx)],use_threads=False).to_pylist()
    if len(ident)!=2 or {x['tic']for x in ident}!={166646191,353969903}or{round(x['parallax'],2)for x in ident}!={392.75}:raise ValueError('aliases')
    h,=[o for o in read('sporeshwo/table3.csv')if o['HD']=='95735']
    if h['OName1']!='Lalande 21185' or 'SOPHIE' not in h['Inst']or int(h['nRV'])!=921:raise ValueError('HWO')
    p=Path('../rv_coord/locks/prongF_cls_northern_lock.json')
    if GUARDS[str(p).removeprefix('../')]!=dig(p):raise ValueError('earlier lock')
    v,=[x for x in json.loads(p.read_bytes())['stars']if x['CPS']=='95735']
    if h['_RA']!=str(v['ra_deg'])or h['_DE'].replace('+','')!=str(v['dec_deg']):raise ValueError('role')
    e=json.loads(Path('sporeshwo/history_extra.json').read_bytes()); pp=H/e['table']
    if pp.stat().st_size!=e['bytes_metadata']or dig(Path(str(pp)+'.json'))!=e['receipt_sha']:raise ValueError('older ledger')
    late=[]
    for src in ['../ttv/remnant/proposal.csv','../k2/tmp/twovisit/member.csv']:
        f=Path(src);r=read(f)
        if len(r)not in [22,12]:raise ValueError('survey')
        yr=[1991.25,2000.,2010.,2016.,2020.,2023.,2027.]
        for obj in r:
            for k in ('pmra','pmdec'):obj[k]=num(obj.get(k),0.)
            obj.update(ra16=obj['ra'],dec16=obj['dec'])
        ctr=np.vstack([pos(q,x)for x in yr for q in r])
        gap=min(np.min(dist(pos(s,x),ctr))for x in yr)
        ids=sum((x.get('tid')in ('166646191','353969903')or x.get('Gaia')==str(idx))for x in r)
        if gap<400. or ids:raise ValueError('new assignment')
        late.append(dict(source=src,sha=dig(f),n=len(r),sep=float(gap),ids=ids))
    with open('../rv_coord/reports/prongF_blind_holdout_results.csv','r')as f:
        vprior=[{k:r[k]for k in ('CPS','SimbadName','P_pred','holdout_set','tier')}for r in csv.DictReader(f)if r['CPS']=='95735']
    w=read('ohp/intersections.csv')
    d=1000./ident[0]['parallax'];mu=np.hypot(float(s['pmra']),float(s['pmdec']))/1000.
    info=dict(gaia=ident,Gaia_pc=d,catalog_discrepancy_pc=float(s['sy_dist']),perspective_m_s_yr=0.02298*d*mu*mu,nominal_HZ=[float(s[k])for k in ('pin','pgh','pmg','pout')],HWO=h,inventory=dig(Path('sporeshwo/history_extra.json')),CLS=v,CLS_prior=vprior,roles=w,additional=late)
    jwrite(A/'check.json',info)
    print('identity',d,info['perspective_m_s_yr'],len(w),min(z['sep']for z in late),len(vprior))
if __name__=='__main__':make()
