"""Summarize a completed discovery run. All counts include both search signs."""
from pathlib import Path
import json,sys
import pandas as pd
import numpy as np
from left19_data import authorize,source,RUN,FOLD,CONTROL
from nearby_catalog import pin
from acquire import sha

def save(name,d):
    pin(FOLD/(name+'.csv'),d.to_csv(index=False,float_format='%.12g',lineterminator='\n').encode())

def run(digest,saveall=False):
    authorize(digest)
    sel=pd.read_csv(RUN/'sample.csv')
    receipts=pd.read_csv(FOLD/'receipts.csv');inv=pd.read_csv(FOLD/'inventory.csv');tested=pd.read_csv(FOLD/'tested.csv')
    assert len(receipts)==111 and not receipts.duplicated(['epic','campaign','product']).any()
    assert set(zip(receipts.epic,receipts.campaign))==set(source())
    assert set(zip(inv.epic,inv.campaign))<=set(source())
    assert set(tested.epic)<=set(inv.epic)
    print('Receipts',receipts.groupby(['status','product']).size().to_dict())
    print('Complete',inv.groupby('tier').size().to_dict())
    if receipts.status.eq('failed').any():
        print(receipts[receipts.status.eq('failed')][['epic','product','error']].to_string(index=False))
    known=pd.read_csv(FOLD/'known.csv')
    display='planet sign p rank FCOR_z SFF_z PDC_z SAP_z offset_z min_drop'.split()
    print(known[display].round(3).to_string(index=False))
    ys=tested[tested.epic.isin(sel.epic)].copy()
    detail=ys.groupby(['sign','track']).agg(tested=('epic','size'),stars=('epic','nunique'),screens=('screen','sum'),
                 highest_min=('min_z','max'),highest_score=('score','max')).reset_index()
    print(detail.round(3).to_string(index=False))
    x=sel.merge(inv,on=['epic','tier'],how='left',suffixes=('','_measured'))
    tables=[]
    for sg in (1,-1):
        for key in ('compact','dense','pair','single','refine_dense','refine_pair','refine_compact'):
            z=ys[(ys.sign==sg)&(ys.track==key)]
            w=z.sort_values(['screen','score'],ascending=False).drop_duplicates('epic').set_index('epic')
            r=x[['epic','tier','tid','train','test','sf','ss','sp','prv','pem','noise_first','q16','q25','one']].copy()
            r['sign']=sg;r['track']=key
            r['trials']=r.epic.map(z.groupby('epic').size()).fillna(0).astype(int)
            r['admitted']=r.epic.map(z.groupby('epic').screen.sum()).fillna(0).astype(int)
            for k in ('epoch','period','duration','radius','min_z','offset_z','min_drop','score','screen'):
                r[k]=r.epic.map(w[k])
            tables.append(r)
    report=pd.concat(tables,ignore_index=True)
    injections=pd.read_csv(FOLD/'injections.csv')
    assert len(injections)==6*sum(inv.epic.isin(sel.epic))
    assert not injections.duplicated(['epic','draw','rad','sign']).any()
    assert injections.groupby(['epic','draw'])[['p','epoch','duration','covered']].nunique().eq(1).all(axis=None)
    injections['any_input']=injections.covered>0
    injections['multi']=injections.covered>=2
    injections['sensitive']=injections.multi&injections.raw_snr.ge(8.)
    injections['strong']=injections.sensitive&injections.admitted
    injections['any_recovery']=injections.single|injections.admitted
    counts=injections.groupby(['tier','rad','sign']).agg(injected=('epic','size'),covered=('any_input','sum'),multi=('multi','sum'),
        multi_z8=('sensitive','sum'),strict=('admitted','sum'),strict_z8=('strong','sum'),single=('single','sum'),
        either=('any_recovery','sum'),coarse=('coarse','sum'),refined=('refined','sum'),diagnostic=('geometry','sum'),wrong=('wrong','sum')).reset_index()
    print(counts.to_string(index=False))
    for sg in (1,-1):
        d=ys[ys.sign==sg].sort_values(['screen','score'],ascending=False)
        print('Most prominent by sign',sg)
        columns='epic tier track epoch period duration min_z min_drop offset_z SAP_z radius max_odd max_chi score screen'.split()
        print(d.drop_duplicates('epic')[columns].head(7).round(4).to_string(index=False))
    if saveall:
        save('accounting',report);save('summary',detail);save('calibration',counts)

if __name__=='__main__':run(sys.argv[1],'--save'in sys.argv)
