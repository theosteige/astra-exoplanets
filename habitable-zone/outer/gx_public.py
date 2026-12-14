"""Bright-source catalogues, hard-coded source/property projections. No time series or event counts."""
from gx_describe import *
FIELDS={'trappist':'Number,Name,RA_ICRS,DE_ICRS,Kmag,Rad,Mass',
        'sso':'SPC,2MASS,GaiaDR2,RAJ2000,DEJ2000,Dist,Gmag,SpType,Teff,Mass,Radius,KnownBin',
        'pines2':'2MASS,RAJ2000,DEJ2000,SpT-O,SpT-NIR'}
SIZE={'trappist':40,'sso':1657,'pines2':131}
def readout(name,blob):
    keys=FIELDS[name].split(',')
    try:
        lines=[x for x in blob.decode('utf8').splitlines()if x.strip()and not x.startswith('#')]
        if len(lines)<3 or lines[0].split('\t')!=keys:raise ValueError('column labels')
        sep=next(j for j,x in enumerate(lines)if re.fullmatch(r'[\-\s]+',x))
        rows=[]
        for x in lines[sep+1:]:
            chunks=[v.strip()for v in x.split('\t')]
            if len(chunks)!=len(keys):raise ValueError('column count')
            rows.append(dict(zip(keys,chunks)))
        if len(rows)!=SIZE[name]:raise ValueError('unexpected size')
    except Exception as e:
        raise ValueError(type(e).__name__+' readout mismatch')from None
    return rows
def execute():
    safe()
    with requests.Session()as con:
        for name,fields in FIELDS.items():
            f=F/('stars_'+name+'.json');d=F/('stars_'+name+'.csv.gz')
            if f.exists():continue
            s=json.loads((F/('fields_'+name+'.json')).read_bytes())
            source=CAT[name]+'/'+LIST[name]
            if set(fields.split(','))-{a['field']for a in s['fields']}or s['catalogue']!=source or 'table2'in source:raise ValueError('schema')
            q={'-source':source,'-out':fields,'-out.max':str(SIZE[name]+1)}
            info=dict(utc=now(),cat=source)
            try:r=con.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params=q,timeout=(30,60),headers={'User-Agent':'CoolHostArchiveStudy/1.0'})
            except requests.RequestException as e:
                info.update(error=type(e).__name__);jwrite(f,info);print(name,info['error'],flush=True);break
            info.update(url=r.url,status=r.status_code,sha256=sha(r.content),nbytes=len(r.content))
            if r.status_code==200:
                try:
                    a=readout(name,r.content);write(d,a);info.update(n=len(a),output=dig(d))
                except ValueError as e:info['error']=str(e)
            jwrite(f,info);print(name,r.status_code,info.get('n'),info.get('error'),flush=True)
            if r.status_code!=200:break
            time.sleep(1.2)
if __name__=='__main__':execute()
