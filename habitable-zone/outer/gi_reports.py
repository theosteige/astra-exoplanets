"""Scan static claim files for every timing host under evaluation."""
from gi_meta import *
import tt_reports
def run():
    if (G/'allocation.json').is_file():raise FileExistsError
    stars={x['tic']:x for x in read(G/'census.csv')if x['interest']=='1'}
    objects=[r for t,rr in catalogs(stars).items() for r in rr]
    write(G/'objects.csv',objects)
    tt_reports.V=G
    if not (G/'reports.json').is_file():tt_reports.run()
if __name__=='__main__':run()
