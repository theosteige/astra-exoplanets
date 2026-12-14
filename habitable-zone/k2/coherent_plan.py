"""Reproduce the proposed K2 double-discovery cohort from frozen metadata."""
from collections import Counter
from pathlib import Path
import json
import pandas as pd
import numpy as np
from acquire import sample,sha,LOCK,D
from coherent_catalog import DEST,write

POSITIVE={'212072539','212154564'}


def read(p):
    return pd.read_csv(p,dtype=str,keep_default_na=False)


def source_ledger():
    result={}
    for label in ('everest','everest2','optics'):
        for z in read(D/label/'receipts.csv').to_dict('records'):
            if label=='optics' and z['source']!='FCOR':continue
            k=(z['epic'],z.get('camp',z.get('campaign')))
            if z.get('status','available')=='available':
                result[k,label]=z['sha256']
    for z in read(D/'inputs.csv').to_dict('records'):
        result[(z['epic'],z['code']),'sff']=z['sha256']
    return result


def select():
    sampled=sample()
    m=read(DEST/'potential.csv').merge(read(DEST/'checks.csv'),on='epic',validate='one_to_one')
    assert len(m)==664 and set(m.epic)=={str(e)for e,v in sampled.items()if v.train==(5,18)and v.test==(16,)}
    spent=set(read(DEST/'c16_inventory.csv').epic)
    ledger=source_ledger()
    reasons=[]
    science=[];requests=[];controls=[]
    for v in m.itertuples():
        source=v.source
        prior=source=='optics'
        control=v.epic in POSITIVE
        r=sampled[int(v.epic)]
        assert (v.tid,v.train,v.test)==(r.tid,'5 18','16')
        accepted='positive_control' if control else 'masked_prior' if prior else 'search'
        why=''
        if control:
            assert v.control and prior and v.epic in spent
        elif v.epic in spent or v.C16_ID=='True' or float(v.C16_arcsec)<105.:
            why='C16 conflict or prior work'
        elif v.k2_excluded=='True':
            why='K2 overlap'
        elif not source:
            why='no paired prior FCOR'
        elif v.flags or not v.Gaia or v.Gaia!=v.tic_gaia:
            why='stellar or identity flag'
        elif v.public_index and not (prior and v.public_index=='k2'):
            why='additional prior flag'
        elif (v.known=='True')!=prior:
            why='unexpected planet record'
        elif not (2500.<float(v.t)<4200. and .075<float(v.r)<=.65 and .075<float(v.mass)<=.7 and float(v.prv)<=51.):
            why='outside temperature radius mass or period'
        if not why:
            if not all(((v.epic,c),label) in ledger for c in ('5','18') for label in (source,'sff')):
                why='incomplete receipts'
            if not control:assert float(v.pair_arcsec)>=105.
        reasons.append(dict(epic=v.epic,reason=why,role=''if why else accepted))
        if why:continue
        z={k:getattr(v,k)for k in ['epic','tid','Gaia','tm_name','ra','dec','pmra','pmdec',
            'train','test','t','r','mass','lum','prv','prg','pmg','pem','dur_h','mag','tmag','parallax','error',
            'source','stellar','control','n_tess','external_overlap','C16_arcsec','pair_arcsec']}
        z.update(role=accepted,external_use='forbidden',c16_role='spent' if control else 'reserved')
        if control:controls.append(z)
        else:science.append(z)
        for c in ('5','18'):
            requests.append(dict(epic=v.epic,campaign=c,role=accepted,source=source,
                                 FCOR=ledger[(v.epic,c),source],SFF=ledger[(v.epic,c),'sff']))
    assert {x['epic'] for x in controls}==POSITIVE
    assert len(requests)==2*(len(science)+len(controls))
    assert not spent.intersection(z['epic']for z in science)
    for name,rows in [('sample',science),('controls',controls),('audit',reasons),('products',requests)]:
        write(name+'.csv',pd.DataFrame(rows))
    print('Science',len(science),'controls',len(controls),'discovery pairs',len(requests),flush=True)
    print('Source',Counter(z['source']for z in science),'external overlap',
          sum(z['external_overlap']=='True'for z in science),flush=True)
    print('Disposition',Counter(z['reason']for z in reasons),flush=True)
    print('k2-only',min(float(z['C16_arcsec'])for z in science),'sample SHA-256',
          sha((DEST/'sample.csv').read_bytes()),flush=True)


if __name__=='__main__':select()
