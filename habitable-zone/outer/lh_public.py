"""Published claims and static alias metadata for LHS 1903, no observation requests."""
from tt_public import *
import tt_reports
from lh_meta import P
TIC='318022259'
def run():
    if (P/'lock.json').is_file():raise FileExistsError
    file=P/'claims.json'
    if not file.is_file():
        row=project(TIC);file.write_text(json.dumps(row,indent=2,sort_keys=True)+'\n')
    row=json.loads(file.read_bytes());print(row['host'],row['flags'],[x['per']for x in row['planet_parameters']],flush=True)
    refs=[x for x in read('cheops/controls.csv')if x['tic']==TIC];assert len(refs)==4
    out=[dict(tic=TIC,name=x['pl_name'],period=x['pl_orbper'],epoch_bjd=x['pl_tranmid'],hours=x['pl_trandur'],depth_ppm=x['depth'],radius=x['pl_rade'])for x in refs]
    write(P/'planets.csv',out)
    entries=[dict(tic=TIC,name=n)for n in [*row['host'].split(', '),'TOI-1730']]
    write(P/'objects.csv',entries)
    tt_reports.V=P
    if not (P/'reports.json').is_file():tt_reports.run()
if __name__=='__main__':run()
