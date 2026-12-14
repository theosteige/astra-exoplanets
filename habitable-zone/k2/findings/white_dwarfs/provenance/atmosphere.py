from pathlib import Path
import requests,json,csv,hashlib,time,datetime,shutil
Q=Path('tmp/wd')
def main():
 y=list(csv.DictReader((Q/'dr3.csv').open()));y=[x for x in y if float(x['Mg'])>10. and .15<float(x['bprp'])<2.]
 assert len(y)==9 and shutil.disk_usage('.').free > 12.25*2**30
 ids=[x['id'] for x in y]
 p={'-source':'J/MNRAS/508/3877/maincat','-out.max':'18','-out':'WDJname,GaiaEDR3,RA_ICRS,DE_ICRS,Pwd,TeffH,e_TeffH,loggH,MassH,chisqH,TeffHe,e_TeffHe,loggHe,MassHe,chisqHe','GaiaEDR3':','.join(ids)}
 for k,host in enumerate(('vizier.cfa.harvard.edu','vizier.cds.unistra.fr','vizier.nao.ac.jp')):
  try:
    r=requests.get('https://'+host+'/viz-bin/asu-tsv',params=p,timeout=(4.,20.)); print(host,r.status_code,len(r.content),flush=True)
    if r.ok and '#Column' in r.text and any(i in r.text.split('\n---')[-1]for i in ids):
        (Q/'atmos.tsv').write_bytes(r.content);(Q/'atmos.json').write_text(json.dumps(dict(url=r.url,sha256=hashlib.sha256(r.content).hexdigest(),utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2)+'\n')
        print('\n'.join(x for x in r.text.splitlines()if x and not x.startswith('#'))[-1250:]);break
    print([s for s in r.text.splitlines()if 'error' in s.lower()][:1],flush=True)
  except Exception as e:print(type(e).__name__,flush=True)
if __name__=='__main__':main()
