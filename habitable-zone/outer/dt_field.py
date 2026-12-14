"""Retry only static aggregates, indexed footprint query after unindexed centroid timeout."""
from dt_positions import *
def run():
    cols="SELECT o.target_name, COUNT(DISTINCT o.obsID) AS n_obs,"+', '.join(f+"(COORD"+str(i)+"(CENTROID(p.position_bounds))) AS c"+str(i)+f.lower() for i in [1,2]for f in ['MIN','AVG','MAX'])+FROM+"WHERE "+PUB+" AND "
    named=static('named',CADC,cols+"o.target_name IN ('Gl445','TOI2120') GROUP BY o.target_name")
    print(named,flush=True)
    for x in read(U/'stars.csv'):
        q=cols+"INTERSECTS(p.position_bounds,CIRCLE('ICRS',"+x['ra16']+","+x['dec16']+",0.12))=1 GROUP BY o.target_name"
        seen=static('near_'+x['target_name'],CADC,q);print(seen,flush=True)
if __name__=='__main__':run()
