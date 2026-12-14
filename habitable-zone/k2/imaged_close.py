"""Build the signed accountability ledger. No new photometry is read."""
import csv,gzip,sys
from pathlib import Path
import pandas as pd
from imaged_summary import summary,manifest
from imaged_access import read,PLAN,RESULTS,emit

DECLINE={
 '248432941':'All three aliases use the same S35 event, which is weak to absent in SAP. Many inverted clocks also pass.',
 '211510580':'The only reviewed event fails the C5 roll correction and matched-control test. Blind signed injections missed.',
 '201785059':'Only two useful K2 points per nominal event, with a shared anomaly in a different star and discrepant TESS depth.',
 '210933299':'Both C4 clocks share an event beside a gap and show aligned anomalies on another star. TESS recovery is weak.',
 '220309058':'Large intra-event scatter and a few extreme cadences dominate both K2 events. The fitted depth depends on width.',
 '210524811':'Strongest K2 event is dominated by one cadence, with discrepant TESS depths and inflated radius proxies.'}


def record(digest):
    summary(digest)
    x=read(RESULTS/'scores.csv.gz')
    y=read(PLAN/'sample.csv')
    z=read(RESULTS/'injection.csv')
    q=[]
    for s in y.itertuples():
        f=x[x.epic==s.epic]
        for sg in (1,-1):
            a=f[f.sign==sg];b=z[(z.epic==s.epic)&(z.sign==sg)]
            n=a.review.sum()
            if sg==1:assert bool(n)==(s.epic in DECLINE)
            q.append(dict(epic=s.epic,tid=s.tid,role=s.role,sign=sg,
                          retained=len(a),reviewed=n,review_max=a.loc[a.review,'z'].max(),
                          review_periods=' '.join(f'{v:.9f}'for v in a.loc[a.review,'period']),
                          z16=float(b.loc[b.radius==1.6,'fixed_z'].iloc[0]),z25=float(b.loc[b.radius==2.5,'fixed_z'].iloc[0]),
                          blind=bool(b.blind.any()),blind_matches=int((b.recovered==True).sum()),
                          blind_review=int((b.review==True).sum()),advance=False,
                          result=DECLINE.get(s.epic,'No dip crossed all thresholds.')if sg==1 else 'Inverted-control search retained in full.'))
    emit(RESULTS/'accounting.csv',pd.DataFrame(q))
    files={Path(k)for k in ('imaged_summary.py','imaged_events.py','imaged_roll.py','imaged_reinjection.py',
        'imaged_close.py','design/pdc_inputs.csv','design/pdc.json','design/imaged/checksum.json')}
    files.update(f for f in RESULTS.rglob('*')if f.is_file()and f.name!='release.json')
    manifest(files)


if __name__=='__main__':record(sys.argv[1])
