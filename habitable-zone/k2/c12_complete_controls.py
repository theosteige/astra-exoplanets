"""Complete the phase tests on all controls previously assessed with fixed centers only."""
from c12_mock import authorize,SEAL,simulate,adjudicate,emit,pd,LOCK,read,np


def run():
    authorize(SEAL)
    panel=read(LOCK/'synthetic.csv');scores=[];shifts=[]
    for s in panel.to_dict('records'):
        if s['evaluated']:scores.append(s);continue
        obs,meta=simulate('LR'.index(s['arm']),s['factor'])
        summary,common,priors,events,q=adjudicate(obs,True)
        sr=summary.pop('ranks')
        assert np.isclose(s['z'],common.z.iloc[0])and np.isclose(s['rank_dim'],common.rank_dim.iloc[0])
        s.update(summary);s.update(sr);scores.append(s)
        shifts.append(q.assign(arm=meta['arm'],factor=meta['factor']))
        print(s['arm'],s['factor'],s['recovered'],s['dim_rank'],s['dim_rank_good'],flush=True)
    assert len(scores)==10 and all(v['evaluated']for v in scores)
    emit(LOCK/'full_panel.csv',pd.DataFrame(scores))
    emit(LOCK/'remaining_shifts.csv.gz',pd.concat(shifts,ignore_index=True))


if __name__=='__main__':run()
