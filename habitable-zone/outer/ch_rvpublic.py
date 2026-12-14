"""Target-only public replay of already registered VizieR and ESO exposures.
Request GJ 160.2 by frozen object ID rather than downloading both full RV surveys.
"""
import requests,json,csv,io,math
from concurrent.futures import ThreadPoolExecutor
from ch_rvread import R,T,G,sha,row,check,read,eso,save,analyze,VIZ
def legacy_subset():
    expected=[r for r in read(R/'exposures.csv')if r['role']=='supplement']
    h={r['id']:r for r in expected if r['archive']=='HARPS_br'}
    c={r['id']:r for r in expected if r['archive']=='CLS_br'}
    sql="SELECT adp_dpid,drs_bjd,drs_ccf_rvc,drs_dvrms,drs_ccf_noise,drs_mask FROM safcat.HARPS_RVCAT_V1 WHERE adp_dpid IN ("+','.join("'"+i+"'"for i in sorted(h))+')'
    r=requests.get('https://archive.eso.org/tap_cat/sync',params={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','MAXREC':'100','QUERY':sql},timeout=(12,80))
    r.raise_for_status();out={}
    for a in csv.DictReader(io.StringIO(r.content.decode('utf-8-sig'))):
        k=a['adp_dpid'].strip();v=h.pop(k);e=float(a['drs_bjd'])
        if abs(e-float(v['mid_bjd_tdb']))>1.e-5 or v['group']!='HARPS_'+a['drs_mask'].strip():raise ValueError('ESO metadata mismatch')
        err=max(abs(1000.*float(a['drs_ccf_noise'])),float(a['drs_dvrms']))
        out[k]=row(G,v['group'],k,e,1000.*float(a['drs_ccf_rvc']),err,'HARPS_br',sha(r.content),r.url)
    if h:raise ValueError('missing ESO rows')
    r=requests.get(VIZ,params={'-source':'J/ApJS/255/8/table6','-out.max':'100','-out':'CPS,Inst,ObID,BJD,RVel,e_RVel','CPS':'hip19165'},timeout=(12,45))
    r.raise_for_status();lines=[x for x in r.text.splitlines()if x.strip()and not x.startswith('#')]
    fields=[q.strip()for q in lines[0].split('\t')];units=[q.strip()for q in lines[1].split('\t')]
    byname=dict(zip(fields,units))
    if [byname[x]for x in ['BJD','RVel','e_RVel']]!=['d','m/s','m/s']:raise ValueError(('VizieR units',byname))
    for ln in lines[3:]:
        a={k:v.strip()for k,v in zip(fields,ln.split('\t'))};k=a['ObID'];v=c.pop(k);e=float(a['BJD'])
        if abs(e-float(v['mid_bjd_tdb']))>1.e-5 or a['CPS']!='hip19165' or 'HIRES_'+a['Inst']!=v['group']:raise ValueError('CLS identity mismatch')
        out[k]=row(G,v['group'],k,e,a['RVel'],a['e_RVel'],'CLS_br',sha(r.content),r.url)
    if c:raise ValueError('missing VizieR rows')
    return [out[r['id']]for r in expected]
def public(code,reference):
    check(code)
    import ch_harps,ch_vizfix
    out=R/'out';out.mkdir(exist_ok=True)
    # Fix input order to the original survey export. Slight order-dependent
    # roundoff affects the ill-conditioned alternate HARPS-mask mass.
    rows={r['key']:r for r in legacy_subset()}
    a=[rows.pop(v['key']) for v in reference if v['source'] in ('CLS_br','HARPS_br')]
    if rows:raise ValueError('unexpected legacy exposures')
    print('matched older HARPS and HIRES by object and ID',len(a),flush=True)
    selected=[r for r in read(R/'exposures.csv')if r['role']=='primary']
    with ThreadPoolExecutor(2)as pool:same=list(pool.map(eso,selected))
    fresh={v['key']:v for v in same+a}
    for saved in reference:
        r=fresh.pop(saved['key'])
        if any(str(r[k])!=str(saved[k])for k in ('group','tic','source'))or any(float(r[k])!=float(saved[k])for k in ('bjd','err','rv')):raise ValueError(('numeric change',saved['key']))
    if fresh:raise ValueError('unexpected ESO observations')
    print('exact archived times, velocities, uncertainties and identity',len(reference),flush=True)
    save('out/rows.csv',same+a)
    ch_vizfix.go(code);ch_harps.go(code)
    fits={'ESPRESSO_CCF':analyze(T,same,'ESPRESSO_CCF'),'GJ160_BULK':analyze(G,a,'GJ160_BULK')}
    for k in ('CLS_br','HARPS_br'):fits[k]=analyze(G,[z for z in a if z['source']==k],k)
    return fits
