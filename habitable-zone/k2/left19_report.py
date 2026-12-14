"""Offline diagnostics for EPIC 246404954 and the other signed first visits."""
from pathlib import Path
import sys,hashlib,json
import pandas as pd,numpy as np
from block19_catalog import emit,pin
F=Path('findings/left19/challenge')
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def main():
    if '--check'in sys.argv:
        k=json.loads((F/'sha256.json').read_bytes())
        for p,h in k.items():assert digest(p)==h,p
    def load(tag):return pd.read_csv(F/(tag+'.csv.gz'))
    v=load('variant');z=load('alias_effect');p=load('alias_freq')
    assert v.trial.nunique()==26 and v.epic.nunique()==11
    C=v[v.best&v['mode'].isin(['FCOR','SFF','PDC','SAP_raw','blinded','main'])].copy()
    tab=C.pivot(index=['epic','sign','trial','mode'],columns='case',values='z').reset_index()
    a=C[C['case'].eq('all')][['epic','sign','trial','mode','n','period','epoch','duration','depth','err','odd','chi']]
    out=tab.merge(a.rename(columns={'odd':'odd_minus_even_z'}))
    assert len(out)==78
    emit(F/'sensitivity.csv',out)
    phase=z[z['case'].eq('all')].pivot(index=['product','mode'],columns='residue',values='z').reset_index()
    emit(F/'residue_classes.csv',phase)
    info=p.groupby(['product','multiple'])[['period','peak_power','fixed_power','drift','days_drift']].median().reset_index()
    emit(F/'frequency_comparison.csv',info)
    assert len(phase)==28 and len(info)==8
    ten=phase[phase['mode']=='ten'];raw=phase[phase['mode']=='raw']
    assert ten[0].max()<2. and raw.loc[:,0:9].min().min()>2.9
    i=load('alias_inject')
    assert len(i)==80 and i.transfer.min()>.96 and i.transfer.max()<1.05
    print('checked',len(v),'variants,',len(out),'primary rows,',len(info),'frequency tests,',len(i),'injections')
    if '--manifest'in sys.argv:
        code='left19_counts.py left19_programs.py left19_stress.py left19_alias.py left19_report.py drift_kernel.py drift_kernel.cpp joint.py imaged_kernel.py findings/left19/sha256.json'.split()
        files=code+[str(k)for k in F.iterdir()if k.is_file()and k.name!='sha256.json']
        pin(F/'sha256.json',(json.dumps({p:digest(p)for p in sorted(files)},indent=2)+'\n').encode())

if __name__=='__main__':main()
