"""Compare the pixel reductions as separate analyses, never as independent data.

No package probability is overwritten. This calculation is a model extension.
The DR4 sensitivity changes the raw likelihood and leaves the companion
population fixed. Covariance calculations compare secondary-host odds only.
"""
from functools import lru_cache
from unittest.mock import patch
from pathlib import Path
import sys
import numpy as np,pandas as pd
import epic211_occurrence as occurrence
import epic211_late_odds as lc
old=lc.old
DIR=old.V/'pixel_grid'
SCALAR=['horne','sap8','pos','horne-no0','horne-no01','horne-no38']
COV=['horne-cov','sap8-cov','pos-cov']
PIPES={k:(k,'radius_base') for k in SCALAR}
PIPES.update({'horne-flat':('horne','flat_base'),'horne-125':('horne','radius_mild'),
    'horne-150':('horne','radius_noise'),'horne-dr4':('horne','radius_base')})
LAWS=['a5','a1','a8','hot','cold']
TESTS={'reference':('strict',{}),'red':('red',{}),'red_global':('allred',{}),
    'composite_weak':('sqrt',{}),'imaging05':('imaging05',{}),'stable':('stable',{}),
    'thermal':('thermal',{}),'triple_ceiling':('strict',dict(eb='ceiling')),
    'no_twin_sed':('strict',dict(composite=False)),'high_bg':('strict',dict(bg=2.)),
    'field_color':('strict',dict(sky='weak_color')),'miss25':('strict',dict(sky='miss25')),
    'no_sed':('off',{}),'loose':('soft',dict(eb='ceiling',boost=1.5,incptp=False))}
@lru_cache(None)
def pixel_grids(law):
    with np.load(DIR/f'grid_{law}_16.npz')as f:
        assert len(set(f['seeds']))==12 and int(f['size'])==65536
        assert np.array_equal(f['mass'],lc.MASS) and np.array_equal(f['radius'],lc.BUCKET)
        assert f['clipped'].max()==0
        return {k:f[k]for k in f if '_' in k}
def run(pilot=False):
    laws=[k for k in LAWS if (DIR/f'grid_{k}_16.npz').is_file()] if pilot else LAWS
    assert laws
    rows=[];rates=[];cov=[]
    # Use the same orbital selection and external rate tables, changing
    # the transit likelihood only. Always run this in a fresh process.
    with patch.object(lc,'grids',pixel_grids):
        lc.spectra.cache_clear();occurrence.unit_area.cache_clear()
        for pipe,(case,shape)in PIPES.items():
            if pilot and not (old.V/'field'/f'{pipe}_200000_2001.npz').is_file():continue
            for name,(mode,kw)in TESTS.items():
                model,sed=lc.settings(mode)
                ref=old.evaluate(pipe,case,shape,model=model,sed=sed,**kw)
                for law in laws:
                    base=dict(pipeline=pipe,case=case,shape=shape,test=name,late=law,orbit=mode)
                    extra,_=lc.report(law,case+'_'+shape,mode)
                    o=lc.update(ref,extra['ultracool'])
                    assert np.isclose(sum(o[k]for k in old.SC),1.)
                    rows.append({**base,**o,**extra,'normal':ref['normal'],'boost':ref['boost'],
                                 'prior_fpp':ref['FPP'],'old_ultra':ref['ultra']})
                    for r in occurrence.experiment(ref,law,mode)[0]:
                        rates.append({**base,**r})
        for case in SCALAR+COV:
            if pilot and not (old.F/f'evidence_{case}_ultra_mam_16.npz').is_file():continue
            for shape in ['radius_base','flat_base','radius_mild','radius_noise']:
                ref=old.companion(case,shape)
                for law in laws:
                    extra,_=lc.report(law,case+'_'+shape)
                    cov.append(dict(case=case,shape=shape,late=law,normal=ref['normal'],
                        stp_over_tp=ref['normal']+extra['ultracool'],**extra))
        lc.spectra.cache_clear();occurrence.unit_area.cache_clear()
    scores=pd.DataFrame(rows)
    if not pilot:
        assert len(scores)==len(PIPES)*len(TESTS)*len(LAWS)
        for f,records in [('integrated_pixel',scores),('occurrence_pixel',pd.DataFrame(rates)),
                          ('covariance_stp',pd.DataFrame(cov))]:
            records.to_csv(DIR/(f+'.csv.gz'),index=False,float_format='%.12g',
                           compression={'method':'gzip','mtime':0})
    print((100*scores.query('test=="reference" and late=="a5"').set_index('pipeline')[
        ['FPP','STP','EBx2P','BEB','BEBx2P','BTP','SEBx2P','PEBx2P']]).round(4))
    print((100*pd.DataFrame(rates).query('test=="reference" and late=="a5" and model in ["central","high","wide_bd"]'
              ).pivot(index='pipeline',columns='model',values='FPP')).round(4))
if __name__=='__main__':run('--pilot'in sys.argv)
