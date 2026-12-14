"""Refresh public claim summaries only, no attachments or observation times."""
import tt_reports,tt_public
from tx_rank import *
import time
def run():
    if (X/'lock.json').exists():raise FileExistsError
    tt_reports.V=X
    if not (X/'reports.json').is_file():tt_reports.run()
    f=X/'fop.json.gz'
    saved=json.loads(gzip.decompress(f.read_bytes()))if f.is_file()else []
    have={x['tic']for x in saved}
    for r in read(X/'stars.csv'):
        t=r['tic']
        if t in have:continue
        try:row=tt_public.project(t)
        except Exception as e:
            print('public metadata failed',t,type(e).__name__,flush=True);continue
        saved.append(row);f.write_bytes(gzip.compress(json.dumps(saved,indent=2,sort_keys=True).encode(),mtime=0))
        if row['source']=='direct':time.sleep(.25)
        if len(saved)%10==0:print('complete',len(saved),flush=True)
    print('accessed',len(saved),'TTV tags',[(v['tic'],v['flags']['TTV'])for v in saved if v['flags']['TTV']])
if __name__=='__main__':run()
