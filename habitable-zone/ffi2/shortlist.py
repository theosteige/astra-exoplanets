"""Rank two-sign checks against earlier discovery clocks. Never read test photometry."""
from evaluate import *
import sys,json
def collect(lo,hi):
    root=Path('cross_checks');stars=pd.read_csv('roster.csv');lines=[]
    for row in stars.iloc[lo-1:hi].itertuples():
        g=row.source_id;f=root/f'{g}.json.gz'
        if not f.exists() or Path(f'forecasts/{g}.json').exists():continue
        v=json.load(gzip.open(f))
        if not v['tests']:continue
        selected=[]
        for j,a in enumerate(v['tests']):
            if a['n']<3 or a['nsec']<2 or a['adjusted']<5.75 or a['rp']>2.50 or a['period']<row.p_venus or a['period']>row.p_mars:continue
            it=fields(g,row,v['metrics'],a,j)
            if it['flags']!='-':continue
            selected.append((it,a))
        if not selected:continue
        sources={}
        for lab in ['checks','tier_checks']:
            p=Path(lab)/f.name
            if p.exists():sources[lab]=json.load(gzip.open(p))['tests']
        for it,a in selected:
            z=it['adjusted'];match='-'
            for k,ls in sources.items():
                for x,b in enumerate(ls):
                    if a['sign']!=b['sign']or abs(a['period']-b['period'])>.01:continue
                    tt=np.array(a['events'])[:,2]
                    phase=(tt-b['epoch']+b['period']*.5)%b['period']-b['period']*.5
                    if max(abs(phase))*24/max(a['dur'],b['dur'])<.6:
                        if match=='-':match=('p'if k=='checks'else'd')+str(x)
            it['original']=match;it['baseline']=a['standard']['z']
            it['combined']=min(it['adjusted'],it['baseline'])+.18*it['adjdrop']+.18*it['adjsec']-.18*max(0,it['opposite']-it['rank'])+.17*min(8,it['pred_test_z'])
            lines.append(it)
    if lines:
        d=pd.DataFrame(lines).sort_values('combined',ascending=False)
        p=Path(f'cross_rank_{lo}_{hi}.csv');d.to_csv(p,index=False)
        print('n above threshold',d.sign.value_counts().to_dict(),flush=True)
        print(d[d.sign==1].drop_duplicates('source_id')[['survey_id','index','tic','period','n','nsec','rp','flux','tglc','tars','adjusted','adjdrop','opposite','pred_test_z','original','baseline']].head(16).round(2).to_string(index=False))
if __name__=='__main__':collect(*map(int,sys.argv[1:]))
