"""Retrieve the Phase 3 ESPRESSO cross-correlation functions for the test.

All input coordinates and available observation IDs were recorded before this
step. Multiple reductions or sky corrections never count as additional nights.
"""
from rv_lock import *
from rv_holdout import O
from httpdata import document,parallel,save,sha,guard
from astropy.io.votable import parse_single_table
from astropy.io import fits
import io,sys,gzip
BASE=O/'espresso';BASE.mkdir(exist_ok=True)
def getlinks(r):
    suffix=r.obs_publisher_did.split('?')[-1]
    f=BASE/str(r.tic)/(suffix+'.xml.gz')
    b=document(r.access_url,f,lambda b:b'VOTABLE'in b,gz=True)
    a=parse_single_table(io.BytesIO(b)).to_table().to_pandas()
    assert a.ID.iloc[0]==r.obs_publisher_did
    h=a[a.eso_category=='ANCILLARY.CCF']
    return h
def ccf(r,all_copies=False):
    links=getlinks(r)
    if not len(links):print('NOCCF',r.tic,r.obs_publisher_did,flush=True);return
    if not all_copies:links=links.iloc[:1]
    for v in links.itertuples():
        assert v.access_url.startswith('https://dataportal.eso.org/dataPortal/file/ADP.')and v.content_length<3.e6
        suffix=v.access_url.split('/')[-1]
        f=BASE/str(r.tic)/(suffix+'.fits.gz')
        if f.exists():continue
        st=time.monotonic()
        b=document(v.access_url,f,lambda b:b[:6]==b'SIMPLE' and len(b)==int(v.content_length),gz=True)
        with fits.open(io.BytesIO(b),checksum=True)as hdus:
            assert all(h.verify_checksum()!=0 and h.verify_datasum()!=0 for h in hdus)
            h=hdus[0].header
            t=float(h['MJD-OBS'])
            assert abs(t-r.t_min)<1./24.+max(r.t_exptime,1.)/86400.
            print('ok',r.tic,h.get('OBJECT'),suffix,len(b),h.get('ESO PRO CATG'),h.get('ESO QC CCF RV'),h.get('ESO QC BJD'),len(hdus),round(time.monotonic()-st,2),flush=True)
def targets():
    t=check();meta=pd.read_csv(LOCK/'metadata.csv');a=meta[meta.instrument_name=='ESPRESSO'].copy()
    g=pd.read_csv(LOCK/'peaks.csv')
    p=g[(g.flag=='agreement')&(g.K0<10.)]
    a['quality']=a.tic.map(p.groupby('tic').rank_score.max()).fillna(0.)
    a['order']=a.tic.map({t:21-j for j,t in enumerate([92226990,147407292,206361964,31716749,124401411,54237857,49831913])}).fillna(0)
    a=a.sort_values(['order','quality','tic','t_min'],ascending=[False,False,True,True]).reset_index(drop=True)
    return a
def start(lo,hi,n,mode='first'):
    a=targets().iloc[lo:hi]
    print('targets',len(a),a.tic.nunique(),flush=True)
    def run(i):
        r=a.loc[i]
        if mode=='links':return getlinks(r)
        return ccf(r,mode=='both')
    errs=parallel(run,a.index.tolist(),n)
    print('end',len(a),errs,flush=True)
if __name__=='__main__':
    for cmd in sys.argv[1:]:
        lo,hi,n,mode=cmd.split(':');start(int(lo),int(hi),int(n),mode)

