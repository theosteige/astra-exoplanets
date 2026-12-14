import requests,time,concurrent.futures as cf
from pathlib import Path
def run(row):
 n,u,q=row
 try:
  with requests.get(u,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),stream=True,timeout=(5,11)) as r:
   b=next(r.iter_content(8500));print(n,r.status_code,b[:160],flush=True)
   Path('probe/probe_'+n+'.txt').write_bytes(b)
 except Exception as e: print(n,str(e)[:150],flush=True)
q="SELECT TOP 1 source_id,ra,dec FROM gaiadr4.gaia_source WHERE source_id=2078347769898116608"
a=[("ESA","https://gea.esac.esa.int/tap-server/tap/sync",q),("GAVO","https://dc.g-vo.org/tap/sync",q.replace('gaiadr4.gaia_source','gaia.dr3lite')),("AIP","https://gaia.aip.de/tap/sync",q),("gavocol","https://dc.g-vo.org/tap/sync","SELECT TOP 100 column_name FROM tap_schema.columns WHERE table_name='gaia.dr3lite'"),("Heidelberg","https://gaia.ari.uni-heidelberg.de/tap/sync",q.replace('gaiadr4','gaiadr3'))]
if __name__=='__main__':
 with cf.ThreadPoolExecutor(2) as p: list(p.map(run,a))
