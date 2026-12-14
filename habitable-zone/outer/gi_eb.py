"""Static binary and catalog flags only. No epoch data, spectroscopy or file inventory."""
from gi_meta import *
import requests,time
import urllib.parse
def archive(query):
    url='https://gea.esac.esa.int/tap-server/tap/sync'
    q=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query)
    r=requests.get(url,params=q,timeout=(9,35));r.raise_for_status()
    rows=list(csv.DictReader(io.StringIO(r.content.decode('utf-8'))))
    return dict(uri=r.url,rows=rows,sha256=hashlib.sha256(r.content).hexdigest(),at=dt.datetime.now(dt.timezone.utc).isoformat())
def run():
    if (G/'allocation.json').is_file():raise FileExistsError
    m=json.loads((G/'metadata.json').read_bytes());out=G/'binary.json'
    d=json.loads(out.read_bytes())if out.exists()else {}
    for k in [3,4]:
        ids={t:q[1] for t,v in m.items()if (q:=re.search('Gaia DR'+str(k)+r' (\d+)',v['host']))}
        print('aliases',k,len(ids),flush=True)
        for table,fields in [('vari_eclipsing_binary','source_id'),('nss_two_body_orbit','source_id'),('gaia_source','source_id,ruwe,ipd_frac_multi_peak,duplicated_source')]:
            name='gaiadr'+str(k)+'.'+table
            if name in d and 'rows'in d[name]:continue
            query='SELECT '+fields+' FROM '+name+' WHERE source_id IN ('+','.join(sorted(ids.values()))+')'
            try:
                r=archive(query);r['ids']=ids;d[name]=r
                print(name,len(r['rows']),flush=True)
            except Exception as e:d[name]=dict(failed=str(e)[:120]);print('failure',name,str(e)[:60],flush=True)
            out.write_text(json.dumps(d,sort_keys=True,indent=2)+'\n')
            time.sleep(.35)
    session=requests.Session()
    for t in sorted(m):
        if t in d and d[t].get('ok'):continue
        try:
            r=session.get('https://tessebs.villanova.edu/search_results',params={'tic':t},timeout=(6,18));r.raise_for_status()
            matches=set(re.findall(r'href="(\d+)"',r.text))
            is_list='Quick search by TIC'in r.text or 'TESS EB catalog'in r.text
            d[t]=dict(uri=r.url,sha256=hashlib.sha256(r.content).hexdigest(),ok=is_list,match=any(int(k)==int(t)for k in matches),n=len(matches),at=dt.datetime.now(dt.timezone.utc).isoformat())
            print('eb',t,is_list,d[t]['match'],len(matches),flush=True)
        except Exception as e:d[t]=dict(failed=str(e)[:120]);print('error',t,type(e).__name__,flush=True)
        out.write_text(json.dumps(d,sort_keys=True,indent=2)+'\n');time.sleep(.3)
if __name__=='__main__':run()
