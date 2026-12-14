"""Spitzer SIA observation metadata only. Never dereference data URLs."""
from ir_check import *
from collections import Counter,defaultdict
import xml.etree.ElementTree as ET
import urllib.parse,gzip
def sia(ra,dec,sr=5,maxrec=5000,**extra):
    r,meta=query('https://irsa.ipac.caltech.edu/SIA',dict(POS=f'CIRCLE {ra} {dec} {sr/3600.:.8f}',COLLECTION='spitzer_sha',MAXREC=maxrec,**extra),timeout=140)
    doc=ET.fromstring(r.content);ok=doc.findall('.//{*}INFO[@name="QUERY_STATUS"]')[-1]
    if ok.attrib['value']not in ['OK','OVERFLOW']:raise ValueError(ok.text)
    fields=[f.attrib['name']for f in doc.findall('.//{*}FIELD')]
    data=[]
    for tr in doc.findall('.//{*}TR'):
        v={k:(c.text or '') for k,c in zip(fields,tr.findall('{*}TD'))}
        data.append(v)
    return data,dict(meta,status=ok.attrib['value'],fields=fields,n=len(data))
def epic():
    path=I/'epic_sia.json.gz'
    if path.exists():doc=json.loads(gzip.decompress(path.read_bytes()))
    else:
        data,meta=sia(RA,DEC,sr=4,maxrec=5000)
        doc=dict(ra=RA,dec=DEC,sr_arcsec=4,tic=TIC,epic=EPIC,meta=meta,data=data)
        path.write_bytes(gzip.compress(json.dumps(doc,separators=(',',':')).encode(),mtime=0))
    data=doc['data'];print(doc['meta']['status'],len(data),Counter((v['instrument_name'],v['obs_id'],v['calib_level']) for v in data).most_common(15),flush=True)
    if data:print(data[0])
if __name__=='__main__':epic()
def observing_logs():
    for name in ['extrasolarplanets','spitzer_obslog']:
        path=I/(name+'.txt.gz')
        if path.exists():continue
        r,meta=query(f'https://irsa.ipac.caltech.edu/data/SPITZER/docs/files/spitzer/{name}.txt',{},timeout=150)
        if len(r.content)<500000:raise ValueError((name,len(r.content)))
        b=gzip.compress(r.content,compresslevel=6,mtime=0)
        meta.update(gz_sha256=sha(b));path.write_bytes(b)
        path.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n')
        print(name,len(b),r.text[:220],flush=True)
