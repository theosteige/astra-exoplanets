"""Source readers for the preallocated signed RV pilot. Call only with the parent-stamped manifest digest."""
import io,csv,gzip,json,requests,math,os,sys,hashlib,shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
import numpy as np
from ch_rvcore import T,G,analyze,numbers,selfcheck
from ch_rvguard import R,save
from ch_fetch import sha,digest,now,put,check_space,read
from ch_clocks import encode
VIZ='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
ESP_URL=VIZ+'?-source=J%2FA%2BA%2F705%2FA260%2Ftoi912e&-out.max=200&-out.all'
UV_URLS=['https://vizier.cfa.harvard.edu/viz-bin/getCatFile?-plus=-%2B&J/A%2BA/505/859/./rv/gj160.2.dat',
         'https://cdsarc.cds.unistra.fr/ftp/J/A+A/505/859/rv/gj160.2.dat']
def check(manifest):
    p=R/'freeze.json'
    if len(manifest)!=64 or digest(p)!=manifest:raise ValueError('RV manifest does not match')
    plan=json.loads(p.read_bytes())
    for f,h in plan['files'].items():
        if digest(f)!=h:raise ValueError('frozen dependency changed '+f)
    if now()<=plan['utc']:raise ValueError('premature access')
    check_space()
    return plan
def row(tic,group,key,bjd,rv,err,source,raw_sha,via):
    return dict(tic=tic,group=group,key=key,bjd=float(bjd),rv=float(rv),err=float(err),source=source,raw_sha=raw_sha,via=via)
def viz():
    r=requests.get(ESP_URL,timeout=(10,50));r.raise_for_status()
    content=[x for x in r.text.splitlines()if x.strip()and not x.startswith('#')]
    fields=[q.strip()for q in content[0].split('\t')];units=[q.strip()for q in content[1].split('\t')]
    if fields[:3]!=['BJD','RV','e_RV']or units[:3]!=['d','m/s','m/s']:raise ValueError(('VizieR units',fields[:3],units[:3]))
    expect={float(x['mid_bjd_tdb']):x for x in read(R/'exposures.csv')if x['role']=='primary'}
    rows=[]
    # Hash the observation table independently of changing VizieR query timestamps.
    data_sha=sha(('\n'.join(content)+'\n').encode())
    for values in content[3:]:
        a=dict(zip(fields,values.split('\t')))
        t=float(a['BJD']);meta=expect.pop(t)
        rows.append(row(T,'ESPRESSO',meta['id'],t,a['RV'],a['e_RV'],'ESPRESSO_VIZIER',data_sha,ESP_URL))
    if expect or len(rows)!=33:raise ValueError('unmatched ESO/VizieR epochs')
    return rows
def eso(v):
    if v['role']not in ('primary','additional')or v['tic']!=str(T):raise ValueError('prior data barred')
    url='https://dataportal.eso.org/dataportal_new/file/'+v['id']
    r=requests.get(url,headers={'Range':'bytes=0-460799'},timeout=(12,35));r.raise_for_status()
    b=r.content;pos=next((j for j in range(0,len(b)-79,80)if b[j:j+8]==b'END     '),None)
    if pos is None:raise ValueError('FITS header end')
    b=b[:(pos//2880+1)*2880]
    h=fits.Header.fromstring(b.decode('ascii',errors='replace'),sep='')
    if abs(float(h['MJD-OBS'])-float(v['mjd_start']))>.0005:raise ValueError('time mismatch')
    if v['archive'] not in str(h.get('INSTRUME','')).upper():raise ValueError('instrument mismatch')
    def field(*keys):
        for k in keys:
            if k in h:return float(h[k])
        raise KeyError(keys[0])
    t=field('ESO QC BJD','ESO DRS BJD');vel=1000.*field('ESO QC CCF RV','ESO DRS CCF RVC')
    err=1000.*field('ESO QC CCF RV ERROR','ESO DRS CCF NOISE')
    if v['mid_bjd_tdb']and abs(t-float(v['mid_bjd_tdb']))>.003:raise ValueError('BJD inconsistent')
    if abs(t-(float(v['mjd_start'])+2400000.5+float(v['seconds'])/172800.))>.008:raise ValueError('BJD outside physical light time')
    return row(T,v['archive'],v['id'],t,vel,err,'ESO_'+v['archive'],sha(b),url)
def uv():
    # Metadata only showed a possible external file. A failed retrieval is not a non-detection.
    errors=[]
    for url in UV_URLS:
        try:
            r=requests.get(url,timeout=(10,30));r.raise_for_status()
            b=r.content
            if b'html' in b[:500].lower():raise ValueError('not a velocity file')
            return b,url
        except Exception as e:errors.append(type(e).__name__+' '+str(e)[:72])
    raise RuntimeError(' / '.join(errors))
def legacy():
    # Existing whole-archive downloads. Never treat these as blind confirmations.
    source=json.loads((R/'guard.json').read_bytes())['bulk_source'];rows=[]
    for i,(ds,name)in enumerate([('HARPS_br','harps_full.csv.gz'),('CLS_br','cls6.tsv.gz')]):
        meta=source[i];url=meta['url']
        h=Path(os.environ.get('HIST','previous'))/'data/rv'/name
        if h.is_file():
            b=gzip.decompress(h.read_bytes())
            if sha(b)!=meta['sha256']:raise ValueError('bulk digest')
        else:
            z=requests.get(url,timeout=(10,120));z.raise_for_status();b=z.content
        identity={r['id']:r for r in read(R/'exposures.csv')if r['archive']==ds}
        content=(x for x in io.StringIO(b.decode('utf-8-sig')) if x.strip()and not x.startswith('#'))
        for a in csv.DictReader(content,delimiter=','if i==0 else'\t'):
            key=a['adp_dpid'if i==0 else 'ObID'].strip()
            if key not in identity:continue
            if i==1 and a['CPS'].strip()!='hip19165':continue
            v=identity.pop(key)
            if i==0:
                if a['main_id_simbad'].strip()!='BD-21   784':raise ValueError('HARPS object mismatch')
                rv=1000.*float(a['drs_ccf_rvc']);err=max(abs(1000.*float(a['drs_ccf_noise'])),float(a['drs_dvrms']))
                epoch=float(a['drs_bjd'])
            else:rv=float(a['RVel']);err=float(a['e_RVel']);epoch=float(a['BJD'])
            if abs(float(v['mid_bjd_tdb'])-epoch)>1.e-5:raise ValueError('epoch mismatch')
            rows.append(row(G,v['group'],key,epoch,rv,err,ds,meta['sha256'],url))
        if identity:raise ValueError('bulk row missing '+ds)
    return rows
def go(manifest):
    plan=check(manifest);out=R/'out'
    if (out/'results.json').exists():raise ValueError('preserve original results')
    start=now();out.mkdir(exist_ok=True)
    failures=[];raw=[];sets={}
    def add(key,rows):
        sets[key]=rows
        print(now(),key,len(rows),'records',flush=True)
    try:
        p=viz();add('ESPRESSO_VIZIER',p);raw+=p
    except Exception as e:failures.append(['VizieR',type(e).__name__,str(e)[:130]])
    def try_eso(x):
        try:return eso(x)
        except Exception as err:return [x['id'],type(err).__name__,str(err)[:100]]
    with ThreadPoolExecutor(2)as pool:
        results=list(pool.map(try_eso,[x for x in read(R/'exposures.csv')if x['role']in ['primary','additional']]))
    failures.extend(x for x in results if isinstance(x,list))
    obs=[x for x in results if isinstance(x,dict)];raw+=obs
    add('ESPRESSO_CCF',[x for x in obs if x['group']=='ESPRESSO'])
    add('HARPS_NEW',[x for x in obs if x['group']=='HARPS'])
    if sets.get('ESPRESSO_VIZIER')and sets['HARPS_NEW']:add('ESPRESSO_PLUS_NEW_HARPS',sets['ESPRESSO_VIZIER']+sets['HARPS_NEW'])
    try:
        b,url=uv();put(out/'uves.dat',b)
        failures.append(['UVES','layout_pending','bytes obtained, verify published column units separately before interpreting'])
    except Exception as e:failures.append(['UVES',type(e).__name__,str(e)[:170]])
    try:
        p=legacy();add('GJ160_BULK',p);raw+=p
        for a in ['CLS_br','HARPS_br']:add(a,[x for x in p if x['source']==a])
    except Exception as err:failures.append(['legacy',type(err).__name__,str(err)[:125]])
    if raw:save('out/rows.csv',raw)
    fits={k:analyze(v[0]['tic'],v,k)for k,v in sets.items()if v}
    final=dict(manifest=manifest,first_request_after=start,utc=now(),results=fits,failures=failures)
    put(out/'results.json',encode(final))
    for k,x in fits.items():
        a=x.get('models',{}).get('base')or{}
        print(k,x['nights'],round(float(a.get('k_ms',0)),3),round(float(a.get('err_ms',0)),3),round(float(a.get('z',0)),3),x['qualified'])
    print('failures',len(failures),str(failures[:3])[:270])
if __name__=='__main__':go(sys.argv[1])
