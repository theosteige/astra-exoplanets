"""Five cool inner hosts, 17 previous positive control products, three public imaging reports."""
from nv_base import *
from ll_fetch import BASE,TERMS,choose,get_one,filebase,parse
import sys,shutil
Y=Path('innerhosts');AL=Y/'allocation.json'
HOSTS={
219780306:([*range(14,27),40,41,*range(47,55),56,57,59,60],[*range(73,85),86]),
207492082:([16,23,25,49,50,51,52,56],[76,77,78,79,83]),
322391844:([16,18,24,57,58],[77,78,83]),
12652442:([28,42],[92]),
428238233:([16,17,24],[57,83])}
CONTROLS={332657786:[8,35,62,99,100],443823169:[7,34,44,45,46,61,71,72,88],92226327:[3,30,107]}
REPORTS={219780306:['43099'],207492082:['40677','46490']}
def selections():
    power={int(t['tic']):t for t in read(Y/'power.csv')}
    sectors={(int(t['tic']),int(t['sector'])):int(t['release'])for t in read(Y/'sectors.csv.gz')if int(t['tic'])in HOSTS}
    roles=[];pre=[]
    for k,(d,h)in HOSTS.items():
        if any(sorted(map(int,power[k][z].split()))!=v for z,v in [('d',d),('h',h)])or power[k]['guard']or sorted(s for t,s in sectors if t==k)!=sorted(d+h):raise ValueError('split')
        m=json.loads((Y/'metadata'/(str(k)+'_sectors.json')).read_bytes())['rows']
        if len(m)!=len({int(x['sector'])for x in m})or not set(d+h)<={int(x['sector'])for x in m}:raise ValueError('geometry')
        for r in sorted(m,key=lambda a:a['sector']):
            s=int(r['sector']);role='D'if s in d else'T'if s in h else'other-sealed'
            roles.append(dict(tic=k,host=power[k]['host'],sector=s,role=role,release=sectors.get((k,s),''),camera=int(r['camera']),ccd=int(r['ccd']),url='',raw_hash=''))
    spent={(int(t['tic']),int(t['sector'])):t for t in read(Path('cache_review.csv.gz'))if int(t['tic'])in CONTROLS and t['plan']=='split.csv'}
    summary={int(t['tic']):t for t in read('control_corrected_summary.csv')}
    for t in read('split.csv'):
        k,s=int(t['tic']),int(t['sector'])
        if k not in CONTROLS or s not in CONTROLS[k]:continue
        if (t['method'],t['role'],t['discovery'])!=('2min','discovery','True'):raise ValueError('spent')
        f=Path(f'observations/{k}/{s:03d}.json');v=json.loads(f.read_bytes());u=spent[k,s]
        if (v['tic'],v['sector'],v['method'],v['url'],v['sha256'],dig(f),v['bytes'])!=(k,s,'2min',u['archive'],u['raw'],u['receipt'],int(u['raw_size']))or not v['url'].endswith('/'+t['file']):raise ValueError('control receipt')
        pre.append(str(f))
        roles.append(dict(tic=k,host=summary[k]['host'],sector=s,role='control',release=int(t['file'].split('-')[-2]),camera=int(t['camera']),ccd=int(t['ccd']),url=v['url'],raw_hash=v['sha256']))
    if len(roles)!=len(set((t['tic'],t['sector'])for t in roles))or any(sum(t['role']==r for t in roles)!=n for r,n in [('control',17),('D',45),('T',24)]):raise ValueError('roster')
    return roles,pre
def scope():
    roles,_=selections()
    if [{k:str(v)for k,v in t.items()}for t in roles]!=read(Y/'roles.csv'):raise ValueError('roles')
    out=[]
    for x in roles:
        if x['role']not in ('D','control'):continue
        tic=x['tic'];sector=x['sector'];tid=f'{tic:016d}'
        prefix=f'tess/public/tid/s{sector:04d}/'+'/'.join(tid[j:j+4]for j in range(0,16,4))+'/'
        suffix=f'-s{sector:04d}-{tid}-{x["release"]:04d}-s_lc.fits'
        pattern=re.escape(BASE+prefix)+'tess[0-9]{13}'+re.escape(suffix)
        if tic in CONTROLS and (not re.fullmatch(pattern,x['url'])or len(x['raw_hash'])!=64):raise ValueError('control path')
        out.append(dict(tic=tic,sector=sector,role=x['role'],prefix=prefix,pattern=pattern,url=x['url'],sha256=x['raw_hash'],camera=x['camera'],ccd=x['ccd']))
    linked=[]
    for k,items in REPORTS.items():
        directory=Y/'public'/str(k)
        rows=json.loads((directory/'metadata.json').read_bytes())['uploaded_files']
        if sorted(x['fid']for x in rows)!=items:raise ValueError('reports')
        for x in rows:
            fid=x['fid'];name=x['fname']
            if not re.fullmatch(f'TIC{k}I-cl20200115'+r'(summary\.pdf|contrastcurve\.txt)',name)or'Robo-AO'not in x['fdesc']:raise ValueError('attachment')
            linked.append(dict(tic=k,file=name,fid=fid,url='https://exofop.ipac.caltech.edu/tess/get_file.php?id='+fid))
    return sorted(out,key=lambda t:(t['role']!='control',t['tic'],t['sector'])),linked
def validate(code):
    if AL.is_symlink()or dig(AL)!=code:raise ValueError('wrong discovery seal')
    z=json.loads(AL.read_bytes())
    for name,h in z['files'].items():
        p=Path(name)
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('dependency '+name)
    a,b=scope()
    if a!=z['requests']or b!=z['reports']or len(a)!=62 or len(b)!=3:raise ValueError('request set')
    return a,b
def verify(folder,x,code,full=False):
    key=filebase(x);r=json.loads((folder/(key+'.json')).read_bytes())
    if r['seal']!=code or r['selection']!=x:raise ValueError('wrong receipt')
    if 'failure'in r:
        if x['role']=='control'or 'mismatch'in r['failure']:raise ValueError('missing control or digest fail')
        return None,r
    if not re.fullmatch(x['pattern'],r['url'])or r['status']!=200 or len(r['sha256'])!=64 or (x['sha256']and x['sha256']!=r['sha256']):raise ValueError('product')
    if not full:return None,r
    f=folder/(key+'.npz')
    if dig(f)!=r['compact']:raise ValueError('compact')
    with np.load(f,allow_pickle=False)as archive:A={k:archive[k]for k in TERMS}
    if {k:sha(v.tobytes()) for k,v in A.items()}!=r['fields']['field_sha']:raise ValueError('fields')
    return A,r
def acquire(code,folder,compare=None):
    a,b=validate(code)
    if not folder.resolve().is_relative_to(Path.cwd()):raise ValueError('directory')
    folder.mkdir(exist_ok=True,parents=True)
    with requests.Session()as session:
        session.headers.update({'User-Agent':'CoolHostArchiveStudy/1.0'})
        for x in a:
            if shutil.disk_usage(folder).free<12*2**30:raise OSError('storage')
            key=filebase(x);data=folder/(key+'.npz');receipt=folder/(key+'.json')
            if receipt.exists():
                verify(folder,x,code,True);continue
            if data.exists():raise FileExistsError(key)
            info=dict(utc=now(),seal=code,selection=x)
            src=verify(compare,x,code)[1]if compare is not None else None
            if src is not None and 'failure'in src:jwrite(receipt,src);continue
            try:
                url,listing=(src['url'],'replay')if src else choose(x,session)
                if not re.fullmatch(x['pattern'],url):raise ValueError('path')
                info.update(url=url,listing=listing)
                raw=get_one(session,url);info.update(status=200,nbytes=len(raw),sha256=sha(raw))
                if x['sha256']and x['sha256']!=info['sha256']:raise ValueError('control hash mismatch')
                A,m=parse(raw,x);info.update(fields=m)
                if src is not None and any(src[k]!=info[k]for k in ['url','seal','sha256','selection','fields']):raise ValueError('repeat mismatch')
                np.savez_compressed(data,**A);info.update(compact=dig(data))
            except Exception as e:
                info['failure']=type(e).__name__+((' '+str(e)[:75])if isinstance(e,ValueError)else'');jwrite(receipt,info)
                print('Failed',key,info['failure'],flush=True)
                if src or x['role']=='control'or 'mismatch'in info['failure']:raise
            else:
                jwrite(receipt,info);print('TESS',key,m['good'],info['sha256'][:14],flush=True)
            time.sleep(1.)
        for x in b:
            receipt=folder/('report'+x['fid']+'.json');data=folder/x['file']
            if receipt.exists():continue
            if data.exists():raise FileExistsError(x['file'])
            info=dict(utc=now(),seal=code,selection=x)
            src=json.loads((compare/receipt.name).read_bytes())if compare is not None else None
            if src and 'failure'in src:jwrite(receipt,src);continue
            try:
                raw=get_one(session,x['url']);info.update(status=200,nbytes=len(raw),sha256=sha(raw))
                if src and src.get('sha256')!=info['sha256']:raise ValueError('report mismatch')
                if len(raw)>4*1024**2 or len(raw)<20 or b'<html'in raw.lower()or b'forbidden'in raw.lower():raise ValueError('public format')
                if data.suffix=='.pdf'and not raw.startswith(b'%PDF-'):raise ValueError('PDF')
                if data.suffix=='.txt'and b'\0'in raw:raise ValueError('text')
                data.write_bytes(raw)
            except Exception as exc:
                info['failure']=type(exc).__name__+((' '+str(exc)[:72])if isinstance(exc,ValueError)else'')
                if src:raise
            jwrite(receipt,info);print('report',x['fid'],info.get('failure','ok'),flush=True);time.sleep(1.)
def receipts(code,folder):
    a,b=validate(code)
    records=[verify(folder,x,code)[1]for x in a]
    for x in b:
        v=json.loads((folder/('report'+x['fid']+'.json')).read_bytes())
        if v['seal']!=code or v['selection']!=x or ('failure'not in v and v['sha256']!=dig(folder/x['file'])):raise ValueError('report receipt')
    return records
if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--discovery':acquire(sys.argv[2],Y/'discovery')
    elif len(sys.argv)==2:print('Verified request counts',list(map(len,validate(sys.argv[1]))))
    else:raise SystemExit('Supply the registered SHA-256.')
