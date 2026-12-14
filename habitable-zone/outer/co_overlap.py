"""Counts from pre-existing public archive pointing metadata only."""
from co_match import *
from nv_guard import vec,norm
import pyarrow.parquet as pq
from scipy.spatial import cKDTree
def isolated(record=False):
    a=pre();b=read(C/'grouped.csv');tree=cKDTree(np.array([sky(z)for z in b]))
    d,j=tree.query([sky(z)for z in a],k=2)
    pairs=[dict(target=z['target_name'],other=b[v]['target_name'],sep=round(float(dd)*206265.,3))for z,v,dd in zip(a,j[:,1],d[:,1])if dd*206265.<400.]
    if record:write(C/'pairs.csv',pairs)
    return [x for x,dd in zip(a,d[:,1])if dd*206265.>=400.]
def run():
    stars=isolated(True);coords=np.array([sky(z)for z in stars]);out=[];sources=[]
    tree=cKDTree(coords)
    sep,j=tree.query(coords,k=2);assert np.min(sep[:,1])*206265.>300.
    root=H/'data/rv';new=Path('../rv_coord/data')
    banks=[('HARPS-legacy',root/'harps.parquet','tel_targ_alpha','tel_targ_delta'),('HARPS-RVBank',root/'rvbank2/table4.parquet','RAJ2000','DEJ2000'),('ESPRESSO-DACE',new/'dace_espresso_all_meta.parquet','ra_deg','dec_deg'),('HARPN-DACE',new/'dace_harpn_meta.parquet','ra_deg','dec_deg'),('HARPS-post17',new/'eso_p3_harps_post2017_meta.parquet','s_ra','s_dec'),('ESPRESSO-P3',new/'eso_p3_espresso_meta.parquet','s_ra','s_dec')]
    counts=[]
    for tag,path,ra,dec in banks:
        z=pq.read_table(path,columns=[ra,dec],use_threads=False)
        a,b=(z[v].to_numpy(zero_copy_only=False).astype('float64')for v in (ra,dec));valid=np.isfinite(a+b)
        x=vec(a[valid],b[valid]);d,j=tree.query(x);ok=d*206265.<120.
        n=np.bincount(j[ok],minlength=len(stars));counts.append(n)
        sources.append(dict(bank=tag,table=path.name,columns=ra+' '+dec,records=len(z),valid=int(sum(valid)),hits=int(sum(ok)),projection=sha(np.column_stack((a,b)).astype('<f8').tobytes())))
    for i,x in enumerate(stars):out.append(dict(target=x['target_name'],nights=x['nights'],**{tag[0]:n[i]for tag,n in zip(banks,counts)}))
    write(C/'other.csv',out);write(C/'other_sources.csv',sources)
    print('stars with >=35 records by archive')
    for z,n in zip(banks,counts):print(z[0],int(sum(n>=35)),int(max(n)))
    print([x['target']for x in out if max(list(x.values())[2:])>=40][:20])
if __name__=='__main__':run()
