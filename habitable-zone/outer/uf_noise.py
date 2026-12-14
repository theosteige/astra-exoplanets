"""Planning only. Hourly noise summaries, no dates, light curves, detections or reserve fields."""
from nv_base import *
from scipy.special import gammainc,ndtr
from scipy.spatial import cKDTree
import pandas as pd
Q=Path('ultrafaint');REF=Path('gaiaultra')
def census():
    Q.mkdir(exist_ok=True)
    if (Q/'allocation.json').is_file():raise ValueError('sealed')
    a=Path('../ffi2/summary.csv.gz');b=Path('../ttv/ridge/roster.csv');c=Path('../ttv/ridge/observed.csv')
    df=pd.read_csv(a,usecols='source_id survey_id nvisit ntars mag hrppm'.split())
    df=df[(df.ntars==0)&(df.nvisit>0)].drop_duplicates('survey_id').drop_duplicates('source_id')
    df=df.rename(columns={'mag':'tmag','hrppm':'hour_ppm'}).assign(bank='original')
    dr=pd.read_csv(b,usecols='source_id rank tic tmag'.split()).merge(
        pd.read_csv(c,usecols='rank tic nvisit n_tars hour_ppm'.split()),on=['rank','tic'],validate='one_to_one')
    dr=dr[(dr.n_tars==0)&(dr.nvisit>0)].copy().assign(bank='ridge')
    keep='source_id tmag nvisit hour_ppm bank'.split()
    z=pd.concat([df[keep],dr[keep]]).drop_duplicates('source_id')
    z=z[np.isfinite(z.hour_ppm)&np.isfinite(z.tmag)&(z.hour_ppm>0)]
    target=pd.read_csv(REF/'tess.csv.gz',usecols=['source_id'])
    if set(target.source_id)&set(z.source_id):raise ValueError('overlap')
    meta=dict(utc=now(),original=dig(a),ridge_roster=dig(b),ridge_observations=dig(c),cut='prior TGLC D aggregates only, one per star, nvisit>=1 and ntars=0')
    print(len(df),len(dr),len(z),z.tmag.quantile([.05,.5,.95,1.]).round(3).tolist())
    z=z.sort_values('source_id');write(Q/'calibration.csv.gz',z[keep].to_dict('records'));jwrite(Q/'sources.json',meta)
def bins():
    maprows=[]
    z=pd.read_csv(Q/'calibration.csv.gz')
    for a in [12.,12.5,13.,13.5,14.,14.5,15.,15.5,16.]:
        u=z[(z.tmag>=a)&(z.tmag<a+.5)].copy()
        if not len(u):continue
        q=np.percentile(u.hour_ppm,np.arange(10,100,10))
        print('T',a,'N',len(u),'p10..90',np.round(q).astype(int))
        maprows.append(dict(lo=a,n=len(u),**{'p%d'%(j*10+10):round(w,3)for j,w in enumerate(q)}))
    write(Q/'calibration.csv',maprows)
if __name__=='__main__':census();bins()
