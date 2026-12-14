"""Summarize all four sign/star dispositions and the limited injection study."""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
from relay_access import check,read,emit,OUT,PLAN,save,sha


def summary():
    c=read(OUT/'controls.csv')
    h=read(OUT/'clocks.csv')
    d=read(OUT/'diagnostics.csv')
    g=read(OUT/'signed_index.csv')
    assert len(g)==4 and len(c)==26
    assert h.review.sum()==g.review.sum()==d.review.sum()
    assert d.stress_pass.sum()==g.stress.sum()
    print('Positive control responses')
    print(c[c.sign==1][['mission','planet','visits','n','z']].round(3).to_string(index=False))
    print('Sign dispositions')
    print(g.round(3).to_string(index=False))
    s=d.sort_values('rating',ascending=False).drop_duplicates(['epic','sign'])
    columns=['epic','sign','period','epoch','duration','z','drop','n5','n18','z5','z18',
       'fcor_zk','sff_zk','sap_zt','main_imbalance','area_radius','review','stress_pass']
    print(s[columns].round(4).to_string(index=False))
    if d.review.any():print(d[d.review][columns].round(4).head(18).to_string(index=False))
    if not (OUT/'injections.csv').exists():return
    x=read(OUT/'injections.csv')
    records=[]
    for key,q in x.groupby(['epic','radius','sign']):
        a=q[q.fixed_budget];b=q[q.blind]
        assert len(a)==12
        records.append(dict(epic=key[0],radius=key[1],sign=key[2],phases=len(a),coverage=a.visible.sum(),
                    both5=((a.k2>=3.)&(a.tess>=3.)&(a.fixed>=5.)).sum(),score8=((a.k2>=3.)&(a.tess>=3.)&(a.fixed>=8.)).sum(),
                    median_fixed=a.fixed.median(),median_visible_throughput=a[a.visible].throughput.median(),
                    blind=len(b),matched=sum(b.matched==True),review=sum(b.review==True)))
    z=pd.DataFrame(records);emit(OUT/'calibration.csv',z)
    print(z.round(3).to_string(index=False))


def close():
    assert (OUT/'REPORT.md').is_file()and (OUT/'calibration.csv').is_file()
    files={p for p in OUT.glob('*')if p.is_file()and p.name!='release.json'}
    files.update({PLAN/'registration.json',PLAN/'seal.json',Path('relay_report.py'),Path('relay_windows.py')})
    save(OUT/'release.json',{str(p):sha(p.read_bytes())for p in sorted(files)})


if __name__=='__main__':
    check(sys.argv[1])
    summary()
    if '--close'in sys.argv:close()
