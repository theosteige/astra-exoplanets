"""Exactly two early TESS sectors for LHS 3154 and the eight spent control products."""
from nv_base import *
from astropy.io import fits
import xml.etree.ElementTree as ET
import sys
L=Path('latecool');AL=L/'allocation.json'
HOST=24108819;CTRL=102734241;CTRL_SECTORS=[14,41,54,55,74,75,81,82]
BASE='https://stpubdata.s3.amazonaws.com/'
TERMS=['TIME','PDCSAP_FLUX','PDCSAP_FLUX_ERR','SAP_FLUX','SAP_FLUX_ERR','SAP_BKG','MOM_CENTR1','MOM_CENTR2','QUALITY']
def scoped():
    a=read(L/'roles.csv')
    expected={(HOST,24):'D',(HOST,25):'D',(HOST,51):'T1',(HOST,78):'T2'}|{(CTRL,s):'control'for s in CTRL_SECTORS}
    if len(a)!=len(expected)or {(int(t['tic']),int(t['sector'])):t['role']for t in a}!=expected:raise ValueError('roles')
    out=[]
    for x in a:
        if x['role']not in ('D','control'):continue
        tic=int(x['tic']);sector=int(x['sector']);tid=f'{tic:016d}'
        prefix=f'tess/public/tid/s{sector:04d}/'+'/'.join(tid[j:j+4]for j in range(0,16,4))+'/'
        suffix=f'-s{sector:04d}-{tid}-{int(x["release"]):04d}-s_lc.fits'
        pattern=re.escape(BASE+prefix)+'tess[0-9]{13}'+re.escape(suffix)
        if tic==CTRL and (not re.fullmatch(pattern,x['url'])or len(x['raw_hash'])!=64):raise ValueError('control path')
        out.append(dict(tic=tic,sector=sector,role=x['role'],prefix=prefix,pattern=pattern,url=x['url'],sha256=x['raw_hash'],camera=int(x['camera']),ccd=int(x['ccd'])))
    return sorted(out,key=lambda r:(r['role']!='control',r['sector']))
def validate(code):
    if AL.is_symlink()or dig(AL)!=code:raise ValueError('wrong discovery seal')
    z=json.loads(AL.read_bytes())
    for name,h in z['files'].items():
        p=Path(name)
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('dependency '+name)
    a=scoped()
    if a!=z['requests']or len(a)!=10:raise ValueError('request set')
    return a
def filebase(x):return str(x['tic'])+'_%03d'%x['sector']
def get_one(session,url,params=None):
    for trial in [1,2]:
        try:resp=session.get(url,params=params,timeout=(24,120),allow_redirects=False)
        except requests.RequestException:
            if trial==1:time.sleep(5.);continue
            raise
        if resp.status_code!=200:raise ValueError('archive HTTP '+str(resp.status_code))
        return resp.content
def choose(x,session):
    if x['url']:return x['url'],'spent'
    b=get_one(session,BASE,{'list-type':'2','prefix':x['prefix'],'max-keys':'100'})
    q=ET.fromstring(b)
    if q.findtext('{*}IsTruncated')!='false':raise ValueError('truncated')
    urls=[BASE+z.text for z in q.findall('.//{*}Key')if re.fullmatch(x['pattern'],BASE+z.text)]
    if len(urls)!=1:raise ValueError('ambiguous product')
    return urls[0],sha(b)
def parse(blob,x):
    with fits.open(io.BytesIO(blob),memmap=False)as h:
        head=h[0].header;lc=h[1].header
        for key in ['tic','sector','camera','ccd']:
            if int(head['TICID'if key=='tic'else key.upper()])!=x[key]:raise ValueError('header')
        if lc['TIMESYS'].strip()!='TDB'or int(lc['BJDREFI'])!=2457000:raise ValueError('TESS time system')
        A={k:np.array(h[1].data[k],dtype=('<f8'if k=='TIME'else '<i4'if k=='QUALITY'else '<f4'))for k in TERMS}
        quality=np.isfinite(A['TIME'])&np.isfinite(A['PDCSAP_FLUX'])&(A['QUALITY']==0)
        if np.sum(quality)<1000 or len(np.unique(A['TIME'][quality]))!=np.sum(quality):raise ValueError('sampling')
        meta=dict(n=int(len(A['TIME'])),good=int(quality.sum()),camera=x['camera'],ccd=x['ccd'],timesys=lc['TIMESYS'],bjdref=lc['BJDREFI'],
             crowd=lc.get('CROWDSAP'),flux_fraction=lc.get('FLFRCSAP'),field_sha={k:sha(v.tobytes())for k,v in A.items()})
    return A,meta
def acquire(code,folder,compare=None):
    assignments=validate(code)
    if not folder.resolve().is_relative_to(Path.cwd()):raise ValueError('directory')
    folder.mkdir(exist_ok=True,parents=True)
    with requests.Session()as session:
        session.headers.update({'User-Agent':'CoolHostArchiveStudy/1.0'})
        for x in assignments:
            key=filebase(x);data=folder/(key+'.npz');receipt=folder/(key+'.json')
            if data.exists()or receipt.exists():raise FileExistsError(key)
            info=dict(utc=now(),seal=code,selection=x)
            try:
                url,listing=choose(x,session)
                if not re.fullmatch(x['pattern'],url):raise ValueError('path')
                info.update(url=url,listing=listing);b=get_one(session,url)
                info.update(status=200,nbytes=len(b),sha256=sha(b))
                if x['sha256']and x['sha256']!=info['sha256']:raise ValueError('control digest')
                A,m=parse(b,x);info.update(fields=m)
                if compare is not None:
                    src=json.loads((compare/(key+'.json')).read_bytes())
                    if any(src[k]!=info[k]for k in ['url','seal','sha256','selection','fields']):raise ValueError('repeat mismatch')
                np.savez_compressed(data,**A);info.update(compact=dig(data))
            except Exception as e:
                info['failure']=type(e).__name__+((' '+str(e)[:60])if isinstance(e,ValueError)else'');jwrite(receipt,info);raise
            jwrite(receipt,info);print('TESS',key,m['good'],info['sha256'][:14],flush=True);time.sleep(1.)
def load(code,folder):
    for x in validate(code):
        key=filebase(x);f=folder/(key+'.npz');r=json.loads((folder/(key+'.json')).read_bytes())
        if r['seal']!=code or r['selection']!=x or r['compact']!=dig(f)or not re.fullmatch(x['pattern'],r['url']):raise ValueError('receipt')
        if x['sha256']and x['sha256']!=r['sha256']:raise ValueError('control mismatch')
        with np.load(f,allow_pickle=False)as archive:A={k:archive[k]for k in TERMS}
        if {k:sha(v.tobytes())for k,v in A.items()}!=r['fields']['field_sha']:raise ValueError('data')
        yield x,A,r
if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--discovery':acquire(sys.argv[2],L/'D')
    elif len(sys.argv)==2:print('Verified',len(validate(sys.argv[1])),'discovery and control products only.')
    else:raise SystemExit('Supply a discovery SHA-256.')
