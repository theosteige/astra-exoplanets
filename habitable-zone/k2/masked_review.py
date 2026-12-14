"""Secondary diagnostics from the published masked tables. No source products are opened."""
from pathlib import Path
from collections import defaultdict
import csv,gzip,io,math,statistics,sys

CAD=.02043348
KEY=['epic','sign','rank']

def entries(p):
    b=p.read_bytes()
    return list(csv.DictReader(io.StringIO((gzip.decompress(b)if p.suffix=='.gz'else b).decode())))

def store(p,rows):
    f=io.StringIO()
    w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
    w.writeheader();w.writerows(rows)
    b=f.getvalue().encode()
    if p.exists():assert p.read_bytes()==b
    else:p.write_bytes(b)

def by(rows):
    ans=defaultdict(list)
    for r in rows:ans[tuple(r[k]for k in KEY)].append(r)
    return ans


def review(area):
    root=Path('findings')/area
    assert area in ['unused19','faint19']
    read=lambda fn:entries(root/fn)
    candidate=by(read('support.csv'))
    stress=by(read('stress_combined.csv'))
    h=by(read('stress_harmonics.csv'))
    e=by(read('edge.csv.gz'))
    w=by(read('edge_summary.csv.gz'))
    catalog={r['epic']:r for r in entries(Path('design')/area/'sample.csv')}
    inv={r['epic']:r for r in read('inventory.csv.gz')}
    details=[];synthesis=[]
    for key,q in candidate.items():
        a,=q
        if a['review']!='True':continue
        fixed,=stress[key]
        labels={k:a[k]for k in KEY}
        r=catalog[a['epic']]
        obs=inv[a['epic']]
        start,end=float(obs['left']),float(obs['right'])
        p,epoch,d,rad=map(lambda k:float(a[k]),('period','epoch','duration','radius'))
        point=defaultdict(list)
        for v in e[key]:point[float(v['center'])].append(v)
        rowset=[]
        for time,loss in sorted(point.items()):
            assert len(loss)==6
            z=[float(v['signed_z'])for v in loss if v['valid']=='True']
            rec=dict(**labels,bkjd=time,models=len(z),lo=min(z)if z else None,hi=max(z)if z else None,
                     median=statistics.median(z)if z else None,
                     reverse=len(z)==6 and max(z)<0,unobservable=not bool(z))
            rowset.append(rec);details.append(rec)
        combined=[float(v['z_all'])for v in w[key]if v['z_all']]
        half=.25+.5*d
        predictions=[epoch+n*p for n in range(math.ceil((start-epoch)/p),math.ceil((end-epoch)/p))]
        safe=[t for t in predictions if start+half<=t<=end-half]
        harmonic={r['arm']:float(r['short_period'])if r['short_period']else math.nan for r in h[key]}
        assert set(harmonic)==set('LR')
        tx=rad**2*float(r['tess_earth'])*(float(r['prg'])/p)**(1/3.)
        kz=rad**2*float(r['k2_earth'])*math.sqrt(float(r['prg'])/48.)*(p/float(r['prg']))**(1/6.)
        summary=dict(**labels,p=p,epoch=epoch,radius=rad,ratio=float(a['ratio']),nominal=a['nominal'],
                     observed=len(point),usable=sum(not v['unobservable']for v in rowset),
                     reversed=sum(v['reverse']for v in rowset),
                     z_all_lo=min(combined,default=None),z_all_hi=max(combined,default=None),
                     raw_z=fixed['full_z'],cut_z=fixed['cut_z'],cut_n=fixed['cut_n'],loss=fixed['lost_area'],
                     z_drift_min=fixed['z_min'],rotation_and_gap=fixed['adverse_clear'],peer_coverage=fixed['eligible_peers'],
                     secondary_abs=fixed['rival_abs_z'],period_d_L=harmonic['L'],period_d_R=harmonic['R'],
                     offset_cad=math.remainder(p/CAD,12.),offset_days=math.remainder(p,1.),
                     forecasts=len(predictions),full_forecasts=len(safe),potential=' '.join(f'{t:.8f}'for t in safe),
                     inside_k2_ideal=kz*math.sqrt(len(safe)),external_geometric_ideal=tx)
        synthesis.append(summary)
    if not synthesis:return
    store(root/'visible.csv',details)
    store(root/'review_diagnostics.csv',synthesis)
    for sg in ['1','-1']:
        group=[v for v in synthesis if v['sign']==sg]
        surviving=[v for v in group if v['rotation_and_gap']=='True'and not v['reversed']]
        print('Sign',sg,'review',len(group),'nominal rotation and gap',sum(v['rotation_and_gap']=='True' for v in group),
              'also no reversed',len(surviving),'fully interior center',sum(v['full_forecasts']>0 for v in surviving))
        if sg=='1':
            for v in group:print(v['epic'],v['p'],v['z_all_lo'],v['z_all_hi'],v['cut_z'],v['reversed'],v['full_forecasts'],
                                v['external_geometric_ideal'],v['offset_cad'])


if __name__=='__main__':review(sys.argv[1])
