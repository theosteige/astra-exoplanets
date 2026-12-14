"""IRSA TAP documented coordinate matching. Send public sky positions only, no private IDs, events or files."""
from zx_public import *
import xml.etree.ElementTree as ET
def query(start,n,label):
    safe()
    if set(KEYS)-{r['column_name']for r in read(Z/'fields.csv.gz')}:raise ValueError('fields')
    roster=read(Z/'pool.csv.gz')[start:start+n]
    if len(roster)!=n:raise ValueError('range')
    p=FOLDER/(label+'.json');o=FOLDER/(label+'.csv.gz')
    if p.exists()or o.exists():raise FileExistsError(label)
    data='pt_ra,pt_dec,radius\n'+''.join('%.10f,%.10f,%.10f\n'%(float(x['ra']),float(x['dec']),float(x['cone'])/3600.)for x in roster)
    if any(not 0<float(x['cone'])<=9. for x in roster):raise ValueError('range')
    field_expr=','.join(CAT+'.'+s for s in KEYS)
    sql='SELECT '+field_expr+' FROM '+CAT+' WHERE CONTAINS(POINT(ra,dec),CIRCLE(TAP_UPLOAD.sky.pt_ra,TAP_UPLOAD.sky.pt_dec,TAP_UPLOAD.sky.radius))=1 AND (fid IN (2,3))'
    args={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','UPLOAD':'sky,param:coords','QUERY':sql,'MAXREC':'20000'}
    info=dict(utc=now(),endpoint=ENDPOINT,params=args,query_sha256=sha(data.encode()),roster=dig(Z/'pool.csv.gz'),start=start,n=n)
    try:r=requests.post(ENDPOINT,data=args,files={'coords':('positions.csv',data,'text/csv')},timeout=(22,120),headers={'User-Agent':'CoolHostArchiveStudy/1.0'})
    except requests.RequestException as e:info['error']=type(e).__name__;jwrite(p,info);print(info['error']);return
    info.update(status=r.status_code,nbytes=len(r.content),sha256=sha(r.content),header=r.headers.get('Content-Type',''))
    if r.status_code==200 and not r.content.lstrip().startswith(b'<'):
        rows=[{k.lower():v for k,v in row.items()}for row in csv.DictReader(io.StringIO(r.content.decode('utf-8-sig')))]
        if len(rows)>=20000 or any(list(t)!=KEYS for t in rows):raise ValueError('schema or overflow')
        if any(t['fid']not in ('2','3')for t in rows):raise ValueError('passband')
        if rows:write(o,rows);info.update(output=dig(o),count=len(rows))
    elif r.content.lstrip().startswith(b'<'):
        try:
            root=ET.fromstring(r.content)
            info['error']=' '.join((x.text or '')for x in root.iter()if x.attrib.get('name')=='QUERY_STATUS'and x.attrib.get('value')=='ERROR')[:270]
        except ET.ParseError:info['error']='HTML'
    jwrite(p,info);print(label,info['status'],info.get('count',0),info.get('error',''),flush=True)
    return info.get('count',0)
if __name__=='__main__':query(0,12,'first12')
