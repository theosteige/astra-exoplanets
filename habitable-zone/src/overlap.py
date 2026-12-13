"""Flag adjacent search targets before any TESS confirmation.

Cross-archive checks include both discovery and reserve lists. Apparent
proximity flags a possible information leak even when no neighbor was fetched.
"""
from select_stars import *
from scipy.spatial import cKDTree
ROOT=Path(__file__).resolve().parents[1]
def sky(ra,de):
    x,y=np.radians(ra),np.radians(de)
    return np.column_stack([np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)])
def run():
    a=pd.read_csv(OUT/'stars.csv',usecols=['tic','source_id','ra16','dec16'])
    b=pd.read_csv(OUT/'hybrid/stars.csv.gz',usecols=['tic','source_id','ra16','dec16'])
    x=pd.concat([a,b],ignore_index=True).drop_duplicates('tic')
    f=pd.read_csv('ffi/cohort.csv',usecols=['source_id','ra','dec']).rename(columns={'ra':'ra16','dec':'dec16'})
    f['tic']=0
    o=pd.read_csv('outer/target_list.csv',usecols=['tic','ra','dec']).rename(columns={'ra':'ra16','dec':'dec16'})
    o['source_id']=0
    p=pd.read_csv(BASE/'results/search_cohorts.csv',usecols=['tic'])
    p=pd.read_parquet(IDX/'local.parquet',columns=['tic','source_id','ra16','dec16']).merge(p.drop_duplicates('tic'),on='tic').drop_duplicates('tic')
    tree=cKDTree(sky(x.ra16,x.dec16))
    result=[]
    for key,tab in [('main',x),('ffi',f),('outer',o),('prior',p)]:
        d=tab[tab.ra16.notna()&tab.dec16.notna()].copy()
        pairs=tree.sparse_distance_matrix(cKDTree(sky(d.ra16,d.dec16)),np.radians(140/3600),output_type='coo_matrix')
        for i,j,delta in zip(pairs.row,pairs.col,pairs.data):
            if key=='main' and i==j:continue
            result.append((int(x.tic.iat[i]),int(x.source_id.iat[i]),key,int(d.tic.iat[j]),int(d.source_id.iat[j]),round(np.degrees(2*np.arcsin(delta/2))*3600,2)))
    r=pd.DataFrame(result,columns='tic gaia sample other_tic other_gaia arcsec'.split()).sort_values(['tic','arcsec'])
    print(len(x),len(r),r.tic.nunique(),r.groupby('sample').size().to_dict(),flush=True)
    print(r[r.tic.isin([365331306,233609595,212961494,289113766,36724086])].to_string(index=False))
    dest=ROOT/'reports/discovery/nearby_samples.csv'
    r.to_csv(dest,index=False)
if __name__=='__main__':run()
