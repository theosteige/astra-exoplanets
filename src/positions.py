from sector import *
import io
from scipy.spatial import cKDTree
from urllib.parse import urljoin
TARGETS=D/'pointings'
def fetch(path):
    url=urljoin('https://tess.mit.edu/public/target_lists/target_lists.html',path)
    sec=int(re.search('S([0-9]+)',path)[1])
    p=TARGETS/f'{sec:03d}.csv.gz'
    buf=document(url,p,lambda a:b'TICID' in a[:2000],gz=True)
    df=pd.read_csv(io.BytesIO(buf),comment='#',skipinitialspace=True)
    df.columns=[a.lower().strip() for a in df.columns]
    df.rename(columns={'ticid':'tic'},inplace=True)
    df['sector']=sec
    df.to_parquet(p.with_suffix('.parquet'),index=False)
def unit(ra,dec):
    r,d=np.radians(ra),np.radians(dec)
    return np.column_stack((np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)))
def collect():
    s=Path("ref/tesspoint.dat").read_text()
    names=re.findall(r'href="(2m/all_targets_[^"]*csv)"',s)
    print('files',len(names),flush=True)
    fail=parallel(fetch,names,3);print(fail)
    tab=pd.concat([pd.read_parquet(p) for p in sorted(TARGETS.glob('*.parquet'))],ignore_index=True)
    print(tab.columns,len(tab),tab.nunique())
    tab.to_parquet(D/'coordinates.parquet',index=False)
if __name__=='__main__':collect()
