"""Archive the completed pre-TOI-2215 control runs. Never extrapolate missing seeds."""
import json
from pathlib import Path
import pandas as pd
import numpy as np

B=Path('results/bright')
H=Path('results/hip8152')
def report():
    # Small output records are canonical. Never require the full collection of
    # partial-result shards to check the summary on a fresh clone.
    runs=B/'control_trials.csv.gz'
    batches=sorted((B/'bootstrap').glob('*_mixed_*.parquet'))
    if batches:
        import pyarrow.dataset as ds
        x=ds.dataset([str(p) for p in batches],format='parquet').to_table().to_pandas()
        assert len(x)==16*len(batches) and not x.duplicated(['tic','seed']).any()
        x.sort_values(['tic','seed']).to_csv(runs,index=False,compression={'method':'gzip','mtime':0})
    x=pd.read_csv(runs)
    records=[]
    for tic,part in x.groupby('tic'):
        observed=part[part.method=='observed'].squeeze(axis=0)
        assert part.seed.to_list()==list(range(631789,631789+len(part)))
        for kind,sub in part.groupby('method'):
            records.append(dict(tic=tic,method=kind,n=len(sub),batches=len(part)//16,planned=256,
                peak_dip=observed.d_snr,peak_inverse=observed.u_snr,score=observed.d_score,
                ge_observed_peak=(sub.d_snr>=observed.d_snr).sum(),
                inverse_ge_observed_peak=(sub.u_snr>=observed.d_snr).sum(),
                ge_observed_score=(sub.d_score>=observed.d_score).sum(),
                inverse_ge_observed_score=(sub.u_score>=observed.d_score).sum(),
                matched_first=(sub.d_match==1).sum(),matched_any=(sub.d_match>0).sum()))
    z=pd.DataFrame(records)
    z.to_csv(B/'control_counts.csv',index=False)
    n=x.groupby(['tic','method']).size().unstack()
    print(n.to_string())
    home=H/'resamples.csv.gz'
    if (H/'bootstrap/actual_1.json').exists():
        import hip_resample_report
        hip_resample_report.main(require_complete=False)
    y=pd.read_csv(home)
    print('HIP 8152',len(y),'stored rows')
    assert not y.duplicated(['method','seed']).any()
    assert len(n)==4
    if len(batches):assert len(x)==len(batches)*16
    print('Counts describe these searches only. None enters the TOI-2215 test.')
if __name__=='__main__':report()
