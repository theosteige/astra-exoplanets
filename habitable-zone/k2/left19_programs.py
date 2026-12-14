"""Program metadata only. No light-curve discovery or holdout pixels."""
from pathlib import Path
import csv,io,json,hashlib,requests,shutil
from block19_catalog import pin
import pandas as pd
Q=Path('findings/left19/challenge')
URL='https://keplergo.github.io/KeplerScienceWebsite/data/GO_all_campaigns_to_date.csv'
HASH='195e8e071c68657e21fb9dd055d717c8a2edf68e12a5429827c64dfda30c7e5d'
def main():
    assert shutil.disk_usage('.').free > 12.25*2**30
    sample=pd.read_csv('design/left19/sample.csv')
    ids=set(sample.epic.astype(str))
    assert len(ids)==32
    req=requests.get(URL,timeout=(6.,45.));req.raise_for_status()
    assert hashlib.sha256(req.content).hexdigest()==HASH
    rows=[]
    for row in csv.reader(io.StringIO(req.content.decode('utf-8-sig'))):
        if len(row)!=6 or row[0].strip()not in ids:continue
        e,a,d,m,p,c=(k.strip()for k in row)
        rows.append(dict(epic=e,ra=a,dec=d,mag=m,program=p,campaign=c,short_label='SC'in p))
    t=pd.DataFrame(rows).sort_values(['epic','campaign'])
    pin(Q/'campaign_metadata.csv',t.to_csv(index=False).encode())
    pin(Q/'campaign_metadata.json',(json.dumps(dict(url=URL,sha256=HASH,nbytes=len(req.content),selected_rows=len(t),targets=len(t.epic.unique()),short_labels=int(t.short_label.sum())),indent=2)+'\n').encode())
    print(len(t),t.short_label.sum())
    print(t[t.epic.isin(['246404954','246179278','246096843','246441512','246281094'])][['epic','program','campaign','short_label']].to_string(index=False))
if __name__=='__main__':main()
