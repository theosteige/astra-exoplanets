"""Freeze the TOI-1449 period and a Kepler cross-check before image retrieval."""
from multi_ext_lock import *
import re
from datetime import datetime
from astropy.time import Time
KIC=4605317; TIC=356158613
NAMES='ref/fields/kic_stpubdata.s3.amazonaws.com_ffi.txt'
PL=Path('results/bright/kepler');PL.mkdir(exist_ok=True)
KDIR=Path('data/focused/356158613/Kepler');KDIR.mkdir(exist_ok=True)
FROZEN=PL/'lock.json'
def pred():
    v=json.loads(FROZEN.read_bytes())
    for f,s in v['files'].items():assert sha(Path(f).read_bytes())==s
    return pd.concat([pd.read_parquet(p)for p in v['runs']],ignore_index=True)
def freeze():
    assert not FROZEN.exists()
    check()
    fs=sorted(F.glob('356158613_main_*.parquet'));assert len(fs)==4
    z=pd.concat([pd.read_parquet(p)for p in fs],ignore_index=True)
    obs=pd.DataFrame(dict(path=re.findall(r'<Key>([^<]*_ffi-cal\.fits)</Key>',Path(NAMES).read_text())))
    obs['id']=[k.split('/')[-1][4:17]for k in obs.path]
    obs['time']=Time([datetime.strptime(k,'%Y%j%H%M%S')for k in obs.id]).tdb.jd-2457000
    cy=np.rint((obs.time-z.epoch.median())/z.period.median()).astype(int);obs['cycle']=cy
    obs['predicted']=cy*z.period.median()+z.epoch.median()
    obs['hours']=(obs.time-obs.predicted)*24.
    obs['test']=obs.id.eq('2012032101442')
    assert obs.test.sum()==1
    j=obs.loc[obs.test].iloc[0]
    tc=z.epoch+j.cycle*z.period
    f=PL/'forecast.csv';obs.to_csv(f,index=False)
    inputs=fs+[f,Path(NAMES),Path('src/kic_lock.py'),Path('reports/kepler_1449_plan.md'),Path('results/known.csv')]
    rec=dict(created_utc=Time.now().isot,files={str(k):sha(k.read_bytes())for k in inputs},runs=list(map(str,fs)),test=j.id,
       mid_btjd=values(tc),ingress_btjd=values(tc-.5*z.days),egress_btjd=values(tc+.5*z.days),hours_estimate=j.hours)
    save(FROZEN,json.dumps(rec,indent=1).encode())
    print('Tmid BTJD',values(tc),'forecast hours',j.hours)
if __name__=='__main__':freeze()
