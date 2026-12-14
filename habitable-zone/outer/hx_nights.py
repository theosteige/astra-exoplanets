"""Rebuild the two time-only overlap audits, without opening any measurements."""
from hx_time import *
ID1,ID2='h0517','h0572'
TIME_SHA='adc5575ad5da9b8635a00f59f8376f74bc34e9ce5a08fbc4b4e45080e852d3ab'
def load_clock():
    scope=permit(TIME_SHA);a={r['id']:r for r in hosts()}
    out=[];splits={r['id']:num(r['split_mjd'])for r in read(DATES/'splits.csv')}
    for p in sorted(DATES.glob('*.csv')):
        if dig(p)!=raw(p.with_suffix('.json'))['output']:raise ValueError('unverified '+p.name)
        if p.stem=='splits':continue
        for i,r in enumerate(read(p)):
            key=r.get('hxid',r['id']);tag=p.stem.split('_')[-1]
            inst='';uid=r.get('recno','');mjd=np.nan
            if tag=='pfs':inst=r['inst'];jd=num(r['jd'])
            elif tag in ('old19','new25','tks20'):
                inst='HIRES';jd=num(r['BJD'])
                if tag=='new25':
                    mjd=num(r['MJD'])
                    if not 0.<jd-mjd-2400000.5<.03:raise ValueError('timing offset')
                    if r['Name']!=SELECTION[key]or not (r['koaid'][:3]=='HI.' or r['koaid']=='-'):raise ValueError('KOA id')
                if tag=='tks20'and r['Inst']!='HIRES':raise ValueError('TKS')
            elif tag in ('rvbank','harps'):
                inst='HARPS';jd=num(r.get('BJD',r.get('drs_bjd')));mjd=num(r.get('mjd_obs'))
                if tag=='harps':
                    uid=r['adp_dpid']
                    if abs(jd-mjd-2400000.5)>.05:raise ValueError('HARPS clock')
            elif tag in ('daceB','daceESP'):
                inst=r['instrument_name'];uid=r['spectrum_id']
                if tag=='daceB':jd=num(r['rjd'])+2400000.
                else:mjd=num(r['obs_start_mjd']);jd=2400000.5+mjd
            elif tag in ('esoESP','esoHAR'):
                inst='HARPS'if tag=='esoHAR'else'ESPRESSO';uid=r['obs_publisher_did'].split('?')[-1]
                mjd=num(r['t_min']);jd=mjd+2400000.5
            else:raise ValueError(tag)
            if tag=='daceB' and inst=='HIRES' and not uid:uid='no-product-id:file-row-'+str(i+1)
            if not uid or not 2450000<jd<2462000:raise ValueError('epoch')
            p0=coords(r);sep=min([dist(p0,pos(a[key],e))for e in YEARS])if p0 is not None else np.nan
            if sep>200:raise ValueError('position '+str(sep))
            if inst.startswith('ESPRESSO'):inst='ESPRESSO'
            if inst.startswith('HARPS'):inst='HARPS'
            flag='old'
            if key==ID1 and inst=='HARPS':
                early=(mjd if np.isfinite(mjd)else jd-2400000.)<splits[key]-.05
                flag='G1'if early else'G2'
            elif key==ID2 and inst=='ESPRESSO':
                flag='B1'if jd-2400000.<splits[key]-.1 else'B2'
            elif tag=='new25' or inst.startswith('PFS'):flag='provisional'
            elif tag=='old19':flag='prev-edition'
            elif tag in ('daceESP','esoESP','esoHAR'):flag='metadata'
            out.append(dict(id=key,source=tag,uid=uid,koaid=r.get('koaid',''),inst=inst,jd=round(jd,9),mjd_utc=mjd,night=int(np.floor(jd)),sep=round(sep,4),role=flag))
    if len(out)!=858:raise ValueError(len(out))
    return out
def overlap(log):
    a=load_clock();summary=[];audit=[];meta=[]
    for key in SELECTION:
        t=[r for r in a if r['id']==key]
        reserved=[r for r in t if r['role']in ('B2','G2')]
        spent=[r for r in t if r['role']not in ('provisional','B2','G2','prev-edition')]
        earlier=[r for r in t if r['role']=='prev-edition']
        for k in sorted({(r['source'],r['inst'],r['role'])for r in t}):
            q=[r for r in t if (r['source'],r['inst'],r['role'])==k]
            meta.append(dict(id=key,source=k[0],inst=k[1],role=k[2],n=len(q),nights=len({x['night']for x in q}),first=min(r['jd']for r in q),last=max(r['jd']for r in q)))
        for r in t:
            if r['role']!='provisional':continue
            def cross(bank):
                near=min(bank,key=lambda x:abs(x['jd']-r['jd']),default=None)
                if near is None:return '',np.inf,False
                delta=abs(near['jd']-r['jd']);conflict=any(abs(q['jd']-r['jd'])<=.60 or q['night']==r['night'] or round(q['jd'])==round(r['jd'])or q['source']=='daceB' and abs(q['jd']+.5-r['jd'])<=.60 for q in bank)
                return near['source'],round(delta,7),conflict
            rr,dr,fr=cross(reserved);ss,ds,fs=cross(spent);oo,do,fo=cross(earlier)
            status='blocked' if fr else 'spent-date' if fs else 'old-edition' if fo else 'new'
            audit.append(dict(**r,blocked_by=rr,reserve_distance=dr,reserved=int(fr),spent_by=ss,spent_distance=ds,spent=int(fs),edition_distance=do,old=int(fo),classification=status))
        for inst in sorted({x['inst']for x in audit if x['id']==key}):
            obs=[r for r in audit if r['id']==key and r['inst']==inst]
            for label in ('all','blocked','spent-date','old-edition','new'):
                pool=[r for r in obs if label=='all'or r['classification']==label]
                summary.append(dict(id=key,instrument=inst,classif=label,rows=len(pool),nights=len({r['night']for r in pool}),span=round(float(np.ptp([r['jd']for r in pool])),2)if pool else'',n_t19=sum(r['old']for r in pool),n_reserved=sum(r['reserved']for r in pool),n_spent=sum(r['spent']for r in pool)))
            if inst=='HIRES':
                if len(earlier)!=sum(r['old']for r in obs)or not all(min(abs(s['jd']-r['jd'])for s in obs)<1e-6 for r in earlier):raise ValueError('T19 overlap')
    for name,z in [('clock',a),('totals',meta),('index',audit),('counts',summary)]:write(log/(name+'.csv'),z)
    for r in summary:print(r['id'],r['instrument'],r['classif'],r['rows'],r['nights'],r['span'])
def run():
    log=HXR/'audit';log.mkdir(exist_ok=False);overlap(log)
if __name__=='__main__':run()
