"""Optical discovery, earlier infrared diagnostic and two public reports only. No SOPHIE network code."""
from qa_diag import *
import pyarrow.compute as pc
AL=QA/'allocation.json';D=QA/'discovery'
IR='rv_infrared/data/prong1_spirou_headers/Gl725A_vfits_headers.csv'
OPT='object bjd a_rv err_a_rv rv err_rv dlw ccf_fwhm ccf_bis halpha berv nad1 nad2 drift'.split()
IRCOL='uri version drsobjn bjd mjdmid berv airmass rv_corr_kms rv_drift_kms wfpdrift_kms mkt_arv_ms mkt_aerv_ms ccf_fwhm ccf_cont ccf_bis tlpeh2o'.split()
SO=Q/'discovery/q05.csv'
def scope():
    h=allowed(AUTH);so,dr=optical();x=roles()
    for f,t in [(QA/'so.csv',so),(QA/'dr.csv',dr),(QA/'aux_geometry.csv.gz',x)]:
        if read(f)!=[{k:str(v)for k,v in y.items()}for y in t]:raise ValueError('changed '+str(f))
    ids=q05()[1];d=[dict(id=q['recno'],bjd=num(q['bjd']))for q in so if q['role']=='D']
    if set(r['id']for r in d)!=ids:raise ValueError('previous QR discovery only')
    vis=[num(u['bjd'])for u in dr if u['use']]
    if len(vis)!=55 or any(u['object']!=N for u in dr if u['use']):raise ValueError('night split')
    prior=previous();old=prior['Gl725A']
    keys=[dict(key=v['key'],bjd=old[v['key']],night=v['night'])for v in x if v['use']]
    if len(keys)!=204 or len({v['night']for v in keys})!=102:raise ValueError('IR subset')
    if any(u['key']in prior['Gl725B']for u in keys):raise ValueError('companion')
    meta=json.loads((QA/'public/359676790/metadata.json').read_bytes())
    attachments=[]
    for item in meta['uploaded_files']:
        name=item['fname'];fid=item['fid']
        if (fid,name)not in [('48345','TIC359676790I-cl20200115summary.pdf'),('42638','TIC359676790I-cl20200115contrastcurve.txt')]or 'Robo-AO'not in item['fdesc']:raise ValueError('Robo-AO')
        attachments.append(dict(fid=fid,name=name,url='https://exofop.ipac.caltech.edu/tess/get_file.php?id='+fid))
    if len(attachments)!=2:raise ValueError('public files')
    return dict(SO=d,DR1=vis,IR=keys,attachments=attachments,IR_fields=IRCOL,DR1_fields=OPT,SO_file=str(SO),DR1_archive=BANK,IR_archive=IR,closed=sorted(int(v['recno'])for v in so if v['role']!='D'))
def verify(code):
    if not AL.is_file()or AL.is_symlink()or dig(AL)!=code:raise ValueError('unknown lock')
    a=json.loads(AL.read_bytes())
    for k,h in a['files'].items():
        p=Path(k)
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('changed '+k)
    s=scope()
    if a['scope']!=s:raise ValueError('scope')
    return s
def validate_so(q):
    a=read(SO)
    if len(a)!=84 or len(set(z['recno']for z in a))!=84:raise ValueError('old QR')
    by={r['id']:r['bjd']for r in q['SO']}
    if any(num(z['BJD'])+2400000.!=by[z['recno']]for z in a):raise ValueError('SOPHIE date')
    return a
def capture(code):
    q=verify(code);pa.set_cpu_count(1);pa.set_io_thread_count(1)
    D.mkdir(exist_ok=True)
    if (D/'source.json').exists():raise FileExistsError('data already captured')
    old=validate_so(q)
    for source in [IR,BANK]:
        p=ROOT/source
        if p.is_symlink()or not p.resolve().is_relative_to(ROOT.resolve()):raise ValueError('source')
    v=pq.read_table(ROOT/BANK,columns=OPT,filters=[('object','=',N),('bjd','in',q['DR1'])],use_threads=False)
    if v.num_rows!=55 or sorted(v['bjd'].to_pylist())!=sorted(q['DR1']):raise ValueError('DR1 date')
    target=[x['key']for x in q['IR']]
    # This local CSV was previously consumed by the parent IR study. Keep only the assigned identifiers.
    p=ROOT/IR;stat=next(z for z in read(SP/'prior_files.csv')if z['path'].endswith('/Gl725A_vfits_headers.csv'))
    if p.stat().st_size!=int(stat['size']):raise ValueError('bank changed')
    chosen={};allowed_ir={r['key']:r['bjd']for r in q['IR']}
    with p.open(newline='')as f:
        reader=csv.DictReader(f)
        if not set(IRCOL)<=set(reader.fieldnames):raise ValueError('infrared columns')
        for r in reader:
            key=product(r['uri'])
            if key not in allowed_ir:continue
            if key in chosen or num(r['bjd'])!=allowed_ir[key]:raise ValueError('IR identity')
            chosen[key]={k:r[k]for k in IRCOL}
    if sorted(chosen)!=sorted(target):raise ValueError('missing prior IR')
    files={};write(D/'DR1.csv',v.to_pylist());write(D/'IR.csv',[chosen[k]for k in target])
    for p in [D/'DR1.csv',D/'IR.csv',SO]:files[str(p)]=dig(p)
    jwrite(D/'source.json',dict(seal=code,utc=now(),files=files,counts=dict(DR1=len(v),IR=len(chosen),SOPHIE=len(old))))
    print('discovery',len(old),'SOPHIE',len(v),'DR1',len(chosen),'IR diagnostic')
    for r in q['attachments']:
        receipt=dict(**r,utc=now(),seal=code)
        try:
            with requests.get(r['url'],stream=True,allow_redirects=False,timeout=(8,27))as resp:
                receipt.update(status=resp.status_code)
                if resp.status_code==200:
                    b=resp.raw.read(4194305,decode_content=True)
                    if not 20<len(b)<4194305 or b'<html'in b.lower()or b'forbidden'in b.lower():raise ValueError('metadata')
                    if r['name'].endswith('.pdf')!=b.startswith(b'%PDF'):raise ValueError('format')
                    f=D/r['name'];f.write_bytes(b)
                    receipt.update(digest=dig(f),bytes=len(b))
        except Exception as exc:receipt.update(error=type(exc).__name__)
        jwrite(D/(r['fid']+'.json'),receipt)
        if receipt.get('status')in (401,403,429):break
        time.sleep(1.5)
def opened(code):
    q=verify(code);meta=json.loads((D/'source.json').read_bytes())
    if meta['seal']!=code or set(meta['files'])!={str(D/'DR1.csv'),str(D/'IR.csv'),str(SO)}:raise ValueError('ledger')
    for k,h in meta['files'].items():
        if dig(Path(k))!=h:raise ValueError('integrity')
    a=validate_so(q);dr=read(D/'DR1.csv');ir=read(D/'IR.csv')
    if len(dr)!=55 or sorted(num(z['bjd'])for z in dr)!=sorted(q['DR1'])or any(z['object']!=N for z in dr):raise ValueError('optical')
    if len(ir)!=204 or [(product(u['uri']),num(u['bjd']))for u in ir]!=[(u['key'],u['bjd'])for u in q['IR']]:raise ValueError('IR')
    return a,dr,ir,q
if __name__=='__main__':
    op,h=sys.argv[1:]
    if op=='--verify':
        q=verify(h);print('PASS',*[len(q[k])for k in ['SO','DR1','IR','attachments','closed']])
    elif op=='--discovery':capture(h)
    else:raise ValueError('action')
