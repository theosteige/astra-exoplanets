"""Retrieve static column names and schema only, no table, PDF, or time-series rows."""
from gx_catalogue import *
from html import unescape
LIST={'trappist':'table1','sso':'targets','pines':'table1','pines2':'table1','times':'table2'}
def fields(b):
    out=[]
    for s in re.findall(r'<TR>.*?</TR>',b.decode(errors='replace'),re.S|re.I):
        q=re.search(r"""name=['"]-out['"].*?value=["']([^"']+)""",s,flags=re.I)
        if not q:continue
        desc=' '.join(unescape(re.sub(r'<[^>]*>',' ',s)).split())
        desc=re.sub(r'\[[^\]]*\]','',desc)
        out.append(dict(field=q.group(1),meaning=desc[:225]))
    return out
def details():
    safe()
    with requests.Session()as con:
        for name,suffix in LIST.items():
            code=CAT[name if name!='times'else'trappist']+'/'+suffix
            f=F/('fields_'+name+'.json')
            if f.exists():continue
            src='https://vizier.cfa.harvard.edu/viz-bin/VizieR-3'
            info=dict(catalogue=code,utc=now())
            try:r=con.get(src,params={'-source':code},timeout=(22,45),headers={'User-Agent':'CoolHostArchiveStudy/1.0'})
            except requests.RequestException as e:
                info.update(error=type(e).__name__);jwrite(f,info);print(name,info['error'],flush=True);break
            info.update(url=r.url,status=r.status_code,sha256=sha(r.content),nbytes=len(r.content))
            if r.status_code==200:
                info['fields']=fields(r.content)
                print(name,len(info['fields']),[k['field']for k in info['fields'][:28]],flush=True)
            jwrite(f,info)
            if r.status_code!=200:break
            time.sleep(1.2)
if __name__=='__main__':details()
