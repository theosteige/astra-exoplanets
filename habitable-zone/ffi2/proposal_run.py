"""Evaluate a discovery-only secondary result without changing the principal list.

This temporary worker redirects only its own discovery lookup for signed tables.
No forecast or reserve access is possible via this entry point.
"""
from diagnose import *
import alternative,photometry,scene,confirm_training
def load_more(g,tag='scores'):
    return saved(g,'proposal_checks'if tag=='checks'else tag)
def run(mode,args):
    w=jobs();roles=pd.read_csv('roles.csv.gz')
    fun={'alternative':alternative.test,'photometry':photometry.train,'scene':scene.fit,'timing':confirm_training.conduct}
    action=fun[mode]
    action.__globals__['saved']=load_more
    for s in args:
        idx,j=map(int,s.split('.'));g=list(w)[idx-1];r,ls=w[g]
        assert not Path(f'forecasts/{g}.json').exists()
        assert not Path(f'reserve/{g}_attempt.json').exists()
        base=saved(g,'checks');info=saved(g,'proposal_checks')
        a=info['tests'][j]
        assert a['sign']==1 and r.survey_id==idx
        if mode=='timing':
            dst=Path(f'timing/{g}_{j}.json.gz')
            if dst.exists():
                x=confirm_training.read_training(dst)
                assert x['test_clock']['period']==a['period']
        if mode=='scene':action(idx,j,w,roles)
        else:action(idx,j,w)
if __name__=='__main__':run(sys.argv[1],sys.argv[2:])
