"""Additional camera and opposite-baseline checks for the deeper discovery screen."""
import detector as det
from excursions import assess
from diagnose import *
def run(limit,names):
    work=jobs();ref=det.pool(work,limit)
    old={int(r.source_id):r for r in pd.read_csv(F/'cohort.csv',usecols=['source_id','ra','dec','tmag']).itertuples()}
    folder=Path(f'proposal_detector_{limit}');folder.mkdir(exist_ok=True)
    extra=Path('proposal_excursions');extra.mkdir(exist_ok=True)
    def select(g,tag='scores'):return saved(g,'proposal_checks' if tag=='checks'else tag)
    det.saved=select
    for name in names:
        idx,ii=map(int,name.split('.'));g=list(work)[idx-1]
        assert not Path(f'forecasts/{g}.json').exists()
        a=saved(g,'proposal_checks')['tests'][ii];r,m,cs=load(g,work)
        res=assess(data_for(cs),a)
        print('STRESS',idx,ii,'sign',a['sign'],res['nflag'],round(res['original'],2),round(res['reduced'],2),round(res['drop'],2),res['n'],r.tars_ok,flush=True)
        dump(res,extra/f'{g}_{ii}.json.gz')
        det.test(idx,ii,work,ref,old,folder)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2:])
