"""Compact per-direction accounting, pairs of signed screens, and forecast closure."""
from geography import *
from pathlib import Path
from collections import Counter
import gzip
DEST=Path('tables')
def write(rows,dst):
    q=pd.DataFrame(rows)
    q.to_csv(DEST/(dst+'.csv.gz'),index=False,compression={'method':'gzip','mtime':0})
    return q
def summarize():
    DEST.mkdir(exist_ok=True)
    crop=pd.read_csv('roster.csv');roles=pd.read_csv('roles.csv.gz')
    jobs={int(g):[(int(x.sec),x.role_code,int(x.cam),int(x.ccd))for x in section.itertuples()]for g,section in roles.groupby('source_id')}
    out=[];files=[];issues=[]
    for r in crop.itertuples():
        g=int(r.source_id)
        p=Path(f'discovery/{g}.json')
        if not p.exists():continue
        src=read(p);intended=jobs[g];actual=src['sectors']
        assert src['planned']==sum(x[1]!='R'for x in intended)
        assert len(actual)==src['received']
        for k,x in actual.items():
            assert (int(k),x['role'],x['cam'],x['ccd'])in intended and x['role']!='R'
            files.append(dict(source_id=g,survey_id=r.survey_id,sec=k,cam=x['cam'],ccd=x['ccd'],role=x['role'],url=x['url'],sha256=x['sha256'],size=x['size'],requested=x['requested'],received=x['received']))
        for s,code,cam,ccd in intended:
            if code=='R'or str(s)in actual:continue
            errors=[v.get('issue','')for v in src.get('issues',[])if v['sec']==s]
            issues.append(dict(source_id=g,survey_id=r.survey_id,sec=s,role=code,skip=src['skip'],reason=' '.join(errors)))
        p2=Path(f'checks/{g}.json.gz');p3=Path(f'tier_checks/{g}.json.gz')
        item=dict(source_id=g,survey_id=r.survey_id,ids=' '.join(map(str,src['ids'])),lane=r.lane,planned=src['planned'],received=src['received'],started=src['started'],complete=src['complete'],npz_sha256=src['npz_sha256'],metadata_sha256=sha(p),forecast=(Path(f'forecasts/{g}.json').exists()))
        for tag,f in [('principal',p2),('extended',p3)]:
            if not f.is_file():continue
            v=json.loads(gzip.decompress(f.read_bytes()))
            assert v['metrics']['source_id']==g
            item[tag+'_status']=v['metrics']['skip']or'scored'
            item[tag+'_n_dim']=sum(t['sign']==1 for t in v['tests'])
            item[tag+'_n_bright']=sum(t['sign']==-1 for t in v['tests'])
            item[tag+'_sha256']=sha(f)
        out.append(item)
    print('DIRECTIONS',len(out),'of',len(crop),'FILES',len(files),'MISSING',len(issues))
    t=write(out,'directions');u=write(files,'products');write(issues,'missing')
    print(t.principal_status.value_counts(dropna=False).to_dict(),u.role.value_counts().to_dict())
    print(t.groupby('lane').agg(selected=('survey_id','size'),planned=('planned','sum'),received=('received','sum')).to_string())
    assert len(files)+len(issues)==int(t.planned.sum())
    trials=[]
    for p in Path('forecasts').glob('*.json'):
        z=read(p);g=z['source_id'];f=Path(f'reserve/{g}_result.json');a=Path(f'reserve/{g}_attempt.json')
        if not f.exists():continue
        res=read(f);w=read(a);q=res['stats'];x=q.get('point',{});y=q.get('integrated',{})
        assert w['digest']==res['forecast']==sha(p)
        assert z['utc']<w['utc']<=min(v['requested']for v in res['visits'].values())
        trials.append(dict(order=z['ordinal'],survey_id=z['survey_id'],tic=z['tic'],source_id=g,period=z['clock']['period'],depth_proxy=z['training_model']['depth'],radius_proxy=z['training_model']['rp'],training_score=z['training_model']['z'],forecast=sha(p),frozen=z['utc'],commit=w['commit'],attempted=w['utc'],first_request=min(v['requested']for v in res['visits'].values()),closed=res['utc'],sectors=' '.join(str(v['sec'])for v in z['tests']),events=x.get('n'),covered_sectors=x.get('nsec'),fixed=x.get('adjusted'),fixed_p=x.get('phase_p'),marginal=y.get('adjusted'),marginal_p=y.get('phase_p'),brightening=q.get('opposite',{}).get('adjusted'),passed=q['passed']))
    if trials:
        df=pd.DataFrame(trials).sort_values('order')
        print(df[['order','tic','events','fixed','marginal','brightening','passed']].to_string(index=False))
        df.to_csv(DEST/'trials.csv',index=False)
if __name__=='__main__':summarize()
