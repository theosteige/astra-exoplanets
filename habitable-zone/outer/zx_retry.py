"""Inspect why the IRSA object dictionary probe had no parseable rows."""
from zx_public import *
import xml.etree.ElementTree as ET
def run():
    safe();source=FOLDER/'pilot.json';old=json.loads(source.read_bytes())
    q=make(read(Z/'pool.csv.gz')[:12])
    if q!=old['query']:raise ValueError('original selector')
    f=FOLDER/'pilot_diagnostic.json'
    if f.exists():raise FileExistsError('prior')
    args={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q}
    r=requests.get(ENDPOINT,params=args,timeout=(22,90),headers={'User-Agent':'CoolHostArchiveStudy/1.0'})
    d=dict(utc=now(),original=dig(source),query=q,status=r.status_code,nbytes=len(r.content),sha256=sha(r.content),content_type=r.headers.get('Content-Type'))
    if r.content.lstrip().startswith(b'<'):
        try:
            root=ET.fromstring(r.content)
            err=' '.join((x.text or '')for x in root.iter()if x.attrib.get('name')=='QUERY_STATUS'and x.attrib.get('value')=='ERROR')
            if err:d['error']=err[:240]
        except ET.ParseError:d['error']='unexpected HTML'
    jwrite(f,d);print(d.get('error',d['content_type']))
if __name__=='__main__':run()
