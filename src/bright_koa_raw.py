"""Public NIRC2 frames. The program's 18-month hold expired in 2023."""
from multi_koa import *
from pathlib import Path
from datetime import datetime,timezone
T=28116365
DIR=Path('data/focused/28116365/NIRC2')
def read():
    q=pd.read_csv(ROOT/'koa_bright_nirc2.csv')
    return q[q.targname=='TOI-4297'].sort_values('utdatetime').copy()
def fetch(r):
    assert pd.Timestamp(r.utdatetime)+pd.DateOffset(months=int(r.propint))<pd.Timestamp.now()
    u='https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand='+r.filehand
    f=DIR/(r.koaid+'.gz')
    def good(b):return b.startswith(b'SIMPLE') and len(b)%2880==0
    b=document(u,f,good,gz=True)
    h=fits.getheader(io.BytesIO(b))
    assert h['INSTRUME'].strip()=='NIRC2'and h['KOAID'].strip()==r.koaid
    print(r.koaid,r.filter,len(b),h.get('ROTPOSN'),h.get('CAMNAME'),h.get('PIXSCALE'),h.get('COADDS'),h.get('ITIME'),flush=True)
if __name__=='__main__':
    q=read()
    if 'test'in sys.argv:fetch(q.iloc[6])
    else:print(len(parallel(fetch,list(q.itertuples()),2)))
