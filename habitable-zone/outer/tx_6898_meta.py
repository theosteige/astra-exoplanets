"""TIC 441158994 prior-art metadata only. Dates, names and measurements excluded."""
from tx_rank import *
from tt_roster import *
import requests
TIC='441158994'
def run():
    old=next(v for v in json.load(gzip.open(X/'fop_final.json.gz'))if v['tic']==TIC)
    q=requests.get(old['url'],timeout=(12,55));q.raise_for_status();assert hashlib.sha256(q.content).hexdigest()==old['raw_sha256']
    d=q.json();m={}
    for k,kk in [('imaging',['itel','iinst']),('spectroscopy',['stel','sinst']),('time_series',['tstel','tscam']),('files',['ftype','fext'])]:
        m[k]=Counter('|'.join(str(v.get(z)or'')for z in kk)for v in d[k])
        print(k,m[k].most_common(8))
    pub=read(H/'ref/exo_ctoi.dat');records=[v for v in pub if TIC in str(v.get('TIC ID',v.get('TIC','')))]
    if not records:records=[v for v in pub if TIC==list(v.values())[0]]
    print('CTOI',len(records),list(records[0].keys())[:19])
    data=dict(source=old['url'],sha256=old['raw_sha256'],categories=m,ctoi_sha256=sha(H/'ref/exo_ctoi.dat'),ephemerides=[dict(tic=TIC,designation=v['CTOI'],epoch=v['Transit Epoch (BJD)'],epoch_error=v['Transit Epoch (BJD) err'],period=v['Period (days)'],period_error=v['Period (days) Error'])for v in records])
    print(data['ephemerides'])
    (X/'metadata6898.json').write_text(json.dumps(data,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':run()
