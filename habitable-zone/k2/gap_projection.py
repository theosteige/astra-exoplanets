"""Post-selection conditional gap diagnostics on already released, masked discovery samples."""
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import sys,hashlib,json
import numpy as np
import pandas as pd
from block19_contrast import local,shape,win,CAD,mad
from block19_calibration import setup,inject
from extended19_calibration import at_gap
from blockedge import split
from clean19_data import match


def precision(k,j,noise):
    """Additional independent variance on rows j after generalized least squares projection."""
    if len(j)==0:return k.copy()
    part=k[:,j]
    gram=part[j,:]
    damp=0. if not np.isfinite(noise) else 1./noise
    if damp>0:
        delta=part@np.linalg.solve(gram+np.eye(len(j))*damp,part.T)
    else:
        delta=part@np.linalg.pinv(gram,hermitian=True,rcond=1.e-11)@part.T
    reduced=k-.5*(delta+delta.T)
    return reduced


def event_scores(v,blocks,degree,bound):
    p,d,e,sg=(v[k]for k in ('period','duration','epoch','sign'))
    edges,trimmed=split(blocks)
    full,details=local(v,blocks,degree,bound,{})
    forced,cut=local(v,trimmed,degree,bound,{})
    records=[]
    for rec in details:
        if not rec['used']:continue
        i='LR'.index(rec['arm']);t,y=blocks[i]
        sig=max(8.,mad(np.diff(y)[np.diff(t)<1.5*CAD])*2**-.5)
        center=rec['center']
        w=win(t,y,sig,center,d,degree,bound)
        ix=np.searchsorted(t,w.x+center-.1*CAD)
        assert np.max(abs(t[ix]-w.x-center))<1.e-7
        pre,post=edges[i]
        lost=np.flatnonzero((pre|post)[ix])
        surviving=any(z['cycle']==rec['cycle']and z['used']for z in cut)
        h=shape(w.x,d)
        result=dict(arm=rec['arm'],cycle=rec['cycle'],center=center,core=rec['inside'],surviving=surviving,
            removed_core=int((h[lost]>.08).sum()),marked=len(lost),all_cadences=len(h),
            left_adjacent=int((h[pre[ix]]>.08).sum()),right_adjacent=int((h[post[ix]]>.08).sum()))
        for code,mat in [('full',w.K),('soft',precision(w.K,lost,3.*w.sig**2)),
                         ('hard',precision(w.K,lost,np.inf))]:
            a=-sg*h@mat@w.y;b=h@mat@h
            if b<rec['w']*1.e-10:a=b=0.
            assert b<=rec['w']*(1.+1.e-8)and b>=0.
            if code=='full':
                assert np.isclose(a,rec['u'])and np.isclose(b,rec['w'])
            result[code+'_u']=a;result[code+'_w']=b
            result[code+'_z']=a/np.sqrt(b) if b>0 else np.nan
        records.append(result)
    return full,forced,records


def aggregate(full,cut,records):
    score=dict(n=full['n'],gapped_n=cut['n'],gapped_z=cut['z'],gapped_drop=cut['drop'],gapped_core=cut['core'])
    score['gapped_ok']=bool(cut['n']>=2 and cut['z']>=5.1 and cut['drop']>=2.75 and cut['core']>=2.8)
    for code in ('full','soft','hard'):
        u=np.array([r[code+'_u']for r in records]);w=np.array([r[code+'_w']for r in records])
        left=np.array([r['arm']=='L'for r in records],dtype=bool)
        value=lambda a,b:a/np.sqrt(b)if b>1.e-20 else np.nan
        a,b=u.sum(),w.sum();z=value(a,b)
        score[code+'_z']=z
        score[code+'_w']=b
        score[code+'_n']=int(sum(w>0.))
        score[code+'_depth']=a/b if b>1.e-20 else np.nan
        score[code+'_se']=b**-.5 if b>1.e-20 else np.nan
        score[code+'_L']=value(u[left].sum(),w[left].sum())
        score[code+'_R']=value(u[~left].sum(),w[~left].sum())
        score[code+'_drop']=min([value(a-i,b-j)for i,j in zip(u,w)if j>0.]or[np.nan])
        if code=='full':
            if full['n']>=2:assert np.isclose(z,full['z'])
            continue
        ratio=b/score['full_w']if score['full_w']>0 else np.nan
        score[code+'_relative_info']=ratio
        if code=='hard':
            score['hard_dz']=(z-score['full_z']*np.sqrt(ratio))/np.sqrt(1.-ratio)if ratio<1.-1.e-8 else np.nan
    return score


def load(project):
    if project=='unused19':
        import unused19_data as src
        import postunused as audit
    elif project=='faint19':
        import faint19_data as src
        import postfaint as audit
    else:raise ValueError(project)
    src.authorize(audit.SEAL)
    audit.verify()
    return src,audit


def jobs(src,audit):
    use=lru_cache(maxsize=24)(src.masked)
    for hit in audit.table('support').to_dict('records'):
        if not hit['review']:continue
        tag=dict(epic=hit['epic'],family='review',trial=str(hit['rank']),recovered=True,can_repeat=True)
        yield tag,hit,use(int(hit['epic']))[1]
    donor=audit.table('matched').set_index('epic')
    def fixed(hit):
        return dict(period=hit['p'],duration=hit['d'],epoch=hit['e'],sign=hit['sign'])
    for hit in audit.table('known').to_dict('records'):
        if not hit['in_grid']:continue
        ep=hit['epic']
        blocks=use(int(ep))[1]
        if hit['sample']=='added_gaps':
            label=int(donor.loc[ep,'donor']);pair=use(label)[1]
            chosen,blocks=match(blocks,{label:pair});assert chosen==label
            assert [len(t)for t,y in blocks]==[int(donor.loc[ep,n])for n in ('matched_left','matched_right')]
        tag=dict(epic=ep,family='known_'+hit['sample'],trial=hit['name'],recovered=hit['recovered'],can_repeat=hit['can_repeat'])
        yield tag,fixed(hit),blocks
    for hit in audit.table('injection').to_dict('records'):
        if hit['missing']:continue
        ep=hit['epic'];r=src.catalog()[int(ep)];inventory,blocks=use(int(ep))
        g=setup(r,inventory,r.ordinal)if hit['family']=='calendar'else at_gap(r,inventory,blocks)
        assert all(abs(g[k]-hit[k])<1.e-7 for k in ('p','e','d','depth'))
        tag=dict(epic=ep,family=hit['family'],trial=str(hit['radius']),recovered=hit['recovered'],can_repeat=hit['can_repeat'])
        v=fixed(dict(g,sign=hit['sign']))
        yield tag,v,inject(blocks,g,hit['sign'])


def run(area):
    src,audit=load(area)
    results=[];events=[]
    for tag,v,arms in jobs(src,audit):
        for degree,width in ((1,3.75),(2,4.),(1,5.)):
            labels=dict(**tag,degree=degree,width=width,**{k:v[k]for k in ('period','duration','epoch','sign')})
            full,cut,records=event_scores(v,arms,degree,width)
            agg=aggregate(full,cut,records)
            if tag['family']=='review'and degree==1 and width==3.75:
                assert abs(agg['full_z']-v['z_raw'])<1.e-4
            results.append(dict(**labels,**agg))
            events.extend(dict(**labels,**row)for row in records)
    df=pd.DataFrame(results)
    base=df[(df.width==3.75)&(df.degree==1)]
    check=base[base.can_repeat&base.recovered]
    print(check.groupby(['family','sign'])[['n','gapped_ok','hard_relative_info','hard_z']].agg(
          {'n':'size','gapped_ok':'sum','hard_relative_info':'median','hard_z':'median'}))
    print(df[(df.family=='review')&(df.sign==1)][['epic','degree','width','n','gapped_n','full_z','soft_z','hard_z',
        'hard_L','hard_R','hard_drop','hard_relative_info','hard_dz']].round(3).to_string(index=False))
    src.emit(src.RESULTS/'projection.csv.gz',df)
    src.emit(src.RESULTS/'projection_events.csv.gz',pd.DataFrame(events))


if __name__=='__main__':run(sys.argv[1])
