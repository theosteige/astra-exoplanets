"""Recheck all public discovery records including ExoFOP raw file and tag descriptions."""
from multi_external import *
import json,sys,zipfile,io,time,datetime,re,hashlib
from bs4 import BeautifulSoup
import requests
from urllib.parse import urlencode
from astropy.io import fits
T=425561347
PRO=Path('ref/prior_scan/2215');PRO.mkdir(exist_ok=True)
HOME=Path('results/tic425561347');P=HOME/'priority';P.mkdir(exist_ok=True)
FD=Path('data/focused/425561347/fop')
ALIAS=['TOI-2215','TOI 2215','TOI2215','TIC 425561347','425561347','19041755-3221152','7414-00326-1','7414-326-1','6756796546685748864','289-199477','190417.54-322115.4']
def get(t,url):
    try:
        p=PRO/t
        if not p.exists():
            r=requests.get(url,timeout=(15,100));r.raise_for_status()
            if len(r.content)>20000000:raise ValueError('too big')
            p.write_bytes(r.content)
            p.with_suffix(p.suffix+'.meta').write_text(json.dumps(dict(url=r.url,stamp=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                sha256=hashlib.sha256(r.content).hexdigest()),indent=2))
        b=p.read_bytes();print(t,len(b),b[:39],flush=True)
        return b
    except Exception as e:print(t,str(e)[:132],flush=True)
def source():
    base=f'https://exofop.ipac.caltech.edu/tess/target.php?id={T}'
    for name,url in [('exofop.json',base+'&json'),('exofop.html',base)]:
        get(name,url)
def files():
    df=pd.read_csv(R/'submitted_files.csv')
    u=df[df.tic==T]
    for item in u.itertuples(index=False):
        if (FD/item.fname).exists():continue
        try:exofopfile(item)
        except Exception as e:print(str(e)[:145],flush=True)
        time.sleep(.35)
def scan():
    t=json.loads((PRO/'exofop.json').read_bytes())
    f=pd.DataFrame(t['files'])
    print(len(f),t['basic_info']['star_names'],flush=True)
    cols=['fid','ftag','fdate','ftype','fname','fdesc','ftoi','fgroup']
    raw=f[cols].copy()
    records=[]
    for obj in raw.itertuples(index=False):
        p=FD/obj.fname
        r=dict(file=p.name,fid=obj.fid,bytes=0,sha256='',read='',hits='',size=0)
        if not p.exists():records.append(r);continue
        x=p.read_bytes();r.update(bytes=len(x),sha256=hashlib.sha256(x).hexdigest())
        assert r['sha256']==json.loads(p.with_suffix(p.suffix+'.json').read_bytes())['sha256']
        b='';kind='metadata'
        if p.suffix in ['.docx','.zip']:
            with zipfile.ZipFile(io.BytesIO(x)) as z:
                names=z.namelist()
                b=' '.join(names)
                if p.suffix=='.docx':
                    import xml.etree.ElementTree as ET
                    text=' '.join(ET.fromstring(z.read('word/document.xml')).itertext())
                    (P/f'{obj.fid}.txt').write_text(text)
                    b+=' '+text;kind='text'
                else:
                    for n in names:
                        if n.lower().endswith(('.txt','.readme','.notes','.md','.plotcfg','.csv','.dat')):
                            b+=' '+z.open(n).read(100000).decode('latin1')
                    kind='names + text'
                (P/f'{obj.fid}_names.txt').write_text('\n'.join(names))
        elif p.suffix in ['.tbl','.apertures','.dat','.plotcfg','.txt']:
            b=x[:4300].decode('latin1') if p.suffix=='.tbl'else x.decode('latin1')
            kind='header'if p.suffix=='.tbl'else'text'
        elif p.suffix in ['.fits','.fz']:
            with fits.open(p)as h:
                b=' '.join(str(d.header)for d in h);kind='FITS headers'
        elif p.suffix=='.pdf':
            import pymupdf
            with pymupdf.open(p)as d:b=' '.join(q.get_text()for q in d)
            kind='PDF'
        elif p.suffix=='.png':
            from PIL import Image
            with Image.open(p)as d:b=str({k:v for k,v in d.info.items() if type(v) is str})
            kind='PNG metadata'
        hits=[m.group()for m in re.finditer(r'(?<!\d)(?:14\.24[0-9]+|[Pp](?:eriod)?\s*[:=]?\s*14\.[0-9]+|2215\.0[23])',b)]
        r.update(size=len(b),read=kind,hits='|'.join(hits[:4]))
        records.append(r)
    q=raw.merge(pd.DataFrame(records),on='fid')
    q['url']='https://exofop.ipac.caltech.edu/tess/get_file.php?id='+q.fid.astype(str)
    q.to_csv(P/'files.csv',index=False)
    print('tags',q.groupby('ftag').size().to_dict(),'missing',sum(q.bytes==0),'hits',q.loc[q.hits!='',['file','hits']].values.tolist()[:8])
    print('site',[(s,str(t).count(s))for s in ['14.24','2215.02','2215.03','5.777','2.216']])
def mast():
    base='https://mast.stsci.edu/api/v0/invoke?'
    d=dict(service='Mast.Caom.Filtered',params=dict(columns='obsid,obs_id,target_name,sequence_number,provenance_name,t_exptime,t_min,t_max,dataproduct_type,obs_collection',
            filters=[dict(paramName='target_name',values=[str(T)]),dict(paramName='obs_collection',values=['TESS'])]),format='json',pagesize=500,page=1)
    x=get('mast.json',base+urlencode({'request':json.dumps(d)}))
    if x:
        a=pd.DataFrame(json.loads(x)['data']);a.to_csv(P/'mast.csv',index=False)
        print(a.groupby(['provenance_name','sequence_number','t_exptime']).size().head(24).to_string())
def lit():
    query=' OR '.join('"'+q+'"'for q in ALIAS[:5])
    for name,url in [('arxiv.xml','https://export.arxiv.org/api/query?'+urlencode(dict(search_query=' OR '.join('all:"'+q+'"'for q in ALIAS[:5]),max_results=50))),
          ('ads.html','https://ui.adsabs.harvard.edu/search/?'+urlencode(dict(q='full:('+query+')'))),
          ('nasa.csv','https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'+urlencode(dict(query="select * from toi where tid=425561347",format='csv'))),
          ('ps.csv','https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'+urlencode(dict(query="select pl_name,hostname,tic_id,pl_orbper,ra,dec from ps where tic_id='TIC 425561347' OR (ra between 286.056 and 286.090 and dec between -32.37 and -32.34)",format='csv')))]:
        get(name,url);time.sleep(2.)
if __name__=='__main__':
    for c in sys.argv[1:]:globals()[c]()
