"""Screen two-CHEOPS-epoch discovery pairs and compare against all available TESS epochs."""
import itertools,json,math
from collections import defaultdict,Counter
from ch_clocks import C,star,tess_curve,read,write,Row,forecast,triage
def run():
    bins=defaultdict(list)
    for a in read(C/'agreement.csv'):
        if a['keep']=='True':bins[int(a['tic']),int(a['sign'])].append(a)
    pairs=[]
    for (t,sg),v in bins.items():
        cand=[]
        for l,r in itertools.combinations(sorted(v,key=lambda x:float(x['mid'])),2):
            dt=float(r['mid'])-float(l['mid'])
            if l['file_key']==r['file_key']or not .52<=float(l['depth'])/float(r['depth'])<=1.92 or not .63<=float(l['hours'])/float(r['hours'])<=1.59:continue
            lo=max(float(l['pl']),float(r['pl']));hi=min(float(l['ph']),float(r['ph']))
            if lo>=hi or dt<lo:continue
            for k in range(math.ceil(dt/hi),math.floor(dt/lo)+1):
                avg=lambda key:.5*(float(l[key])+float(r[key]))
                x=dict(tic=t,host=star(t).name,epoch=float(l['mid']),p=dt/k,depth=avg('depth'),hours=avg('hours'),sign=sg,left=l['file_key'],right=r['file_key'],cycles=k,zleft=float(l['floor']),zright=float(r['floor']))
                x['combined']=math.hypot(x['zleft'],x['zright'])
                cand.append(x)
        if not cand:continue
        seq=tess_curve(t);raw=tess_curve(t,raw=True)
        for x in cand:
            a=triage.assess(seq,Row(**x));b=triage.assess(raw,Row(**x))
            fore=forecast(t,x)
            x.update(tess_n=a.get('nvis',0),tess_z=a.get('zc',0),tess_ll=a.get('dln_fixed',0),sap_z=b.get('zc',0),sap_ll=b.get('dln_fixed',0),forecast_n=len(fore),forecast=json.dumps(fore),details=a.get('details','[]'))
            x['screen']=bool(min(x['zleft'],x['zright'])>=3.0 and x['tess_n']>0 and x['tess_z']>2. and x['tess_ll']>0. and x['sap_ll']>0. and math.hypot(x['combined'],x['tess_z'])>=5.75)
            pairs.append(x)
    if pairs:write('pairs.csv',pairs)
    print('pairs',len(pairs),'by sign and host',Counter((x['sign'],x['host'])for x in pairs),'screen',sum(x['screen'] for x in pairs))
    for x in sorted(pairs,key=lambda x:-x['tess_ll'])[:3]:print(x['host'],x['sign'],x['p'],x['tess_n'],x['tess_ll'],x['forecast_n'])
if __name__=='__main__':
    if (C/'prospective/freeze.json').is_file():raise RuntimeError('frozen')
    run()
