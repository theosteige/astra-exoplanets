"""Post-selection exploratory stress tests only on the registered training arms."""
from pathlib import Path
from collections import defaultdict
import sys
import pandas as pd
import numpy as np
from postextended import SEAL,verify,table
from extended19_data import RESULTS,authorize,catalog,groups,masked,emit
from blockchallenge import ensemble,competition,assess
from blockedge import probe


def test(selected,groups,masked,dest):
    cases=defaultdict(list)
    for c,g in groups.items():
        local=selected[selected.epic.isin(map(str,g))].copy()
        if not len(local):continue
        members={}
        for epi,r in g.items():
            if r.role!='discovery':continue
            inv,arms=masked(epi)
            if inv['complete']and min(len(t)for t,_ in arms)>130:members[str(epi)]=(inv,arms)
        profile=ensemble(members)
        for a in local.to_dict('records'):
            epi=a['epic'];labels=dict(epic=epi,sign=a['sign'],rank=a['rank'])
            arms=members[epi][1]
            fits,rotation,events=competition(a,arms,profile,epi,labels)
            cut,details=probe(a,arms,labels)
            drift=assess(fits,events,labels)
            assert abs(cut['full_z']-a['z_raw'])<1.e-4
            intact=bool(cut['cut_n']>=2 and cut['cut_z']>=5.1 and cut['cut_drop']>=2.75 and cut['cut_core']>=2.8)
            combined={**cut,**drift,'review':a['review'],'nominal':a['nominal'],'radius':a['radius'],'intact':intact,
                      'adverse_clear':bool(a['review']and a['nominal']and intact and drift['inspect'])}
            for name,rows in [('combined',[combined]),('gap',details),('models',fits),('harmonics',rotation),('events',events)]:
                cases[name].extend(rows)
    for name,rows in cases.items():
        data=pd.DataFrame(rows)
        emit(dest/('stress_'+name+'.csv'),data)
        if name=='combined':
            assert len(data)==len(selected)
            print(data.groupby(['review','sign'])[['intact','inspect','adverse_clear']].agg(['sum','size']))
            print(data[data.review&((data.sign==1)|data.adverse_clear)]
                [['epic','period','radius','sign','full_z','cut_z','cut_n','lost_area','z_min','drop_min','core_min',
                'direct','robust','wing','positive','rival_abs_z','adverse_clear']].round(4).to_string(index=False))


if __name__=='__main__':
    authorize(SEAL)
    verify()
    test(table('support'),groups(),masked,RESULTS)
