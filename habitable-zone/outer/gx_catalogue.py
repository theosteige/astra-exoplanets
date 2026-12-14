"""Exact catalogue landing pages only for bibliographic records of interest."""
from gx_cds import *
from nv_viz import table_rows
CAT={'sso':'J/A+A/645/A100','eden':'J/AJ/165/149','trappist':'J/MNRAS/497/3790','pines':'J/AJ/163/253','pines2':'J/AJ/164/252'}
def collect():
    safe()
    with requests.Session()as con:
        for name,code in CAT.items():
            f=F/('cat_'+name+'.json')
            if f.exists():continue
            src='https://vizier.cfa.harvard.edu/viz-bin/VizieR-2'
            info=dict(catalogue=code,utc=now())
            try:r=con.get(src,params={'-source':code},timeout=(22,45),headers={'User-Agent':'CoolHostArchiveStudy/1.0'})
            except requests.RequestException as e:
                info.update(error=type(e).__name__);jwrite(f,info);print(name,info['error'],flush=True);break
            info.update(url=r.url,status=r.status_code,sha256=sha(r.content),nbytes=len(r.content))
            if r.status_code==200:
                info['tables']=table_rows(r.content)
                print(name,len(r.content),[(k['path'],k['n'],k['description'][:34])for k in info['tables'][:6]],flush=True)
            jwrite(f,info)
            if r.status_code!=200:break
            time.sleep(1.2)
if __name__=='__main__':collect()
