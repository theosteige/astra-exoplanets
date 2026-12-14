"""Identify the two short integer collisions in the community byte screen."""
from pathlib import Path
from zipfile import ZipFile
import json,sys
from coherent_aliases import digest
from faint19_catalog import DEST,read,pin

def verify():
    hits=json.loads((DEST/'identifiers.json').read_bytes())['sources']
    assert not hits['H24033274']['hits']
    rows=[h for k in hits for h in hits[k]['hits'] if h['field']!='prior_control']
    assert len(rows)==2 and all(h['epic']=='212760386' and h['field']=='tid' and h['term']=='716486' for h in rows)
    assert set(read(DEST/'sample.csv').query("tid=='716486'").epic)=={'212760386'}
    review=json.loads((DEST/'id_review.json').read_bytes())
    assert review['Skydex']['field']=='bp_rp'and review['Exofinder']['field']=='period_days'
    assert review['Skydex']['value']==review['Exofinder']['value']=='0.716486'

def inspect(exo,sky):
    refs=json.loads((DEST/'identifiers.json').read_bytes())['sources']
    out={}
    for key,p in (('Exofinder',exo),('Skydex',sky)):
        assert digest(p)==refs[key]['sha256']
        hit,=[r for r in refs[key]['hits'] if r['field']!='prior_control']
        with ZipFile(p)as z:b=z.read(hit['member'])
        i=hit['byte'];left=b.rfind(b'\n',0,i)+1
        assert b[i-2:i+6]==b'0.716486'
        if key=='Exofinder':
            assert b[left:i].strip()==b'"period_days": 0.'
            field='period_days'
        else:
            head=b.split(b'\n',1)[0].split(b',')
            field=head[b[left:i].count(b',')].decode()
            assert field=='bp_rp'
        out[key]=dict(**{k:hit[k]for k in ('epic','term','member','byte')},field=field,value='0.716486',
                      verdict='Fractional digits of unrelated numerical value')
    pin(DEST/'id_review.json',(json.dumps(out,indent=2)+'\n').encode())

if __name__=='__main__':
    if len(sys.argv)>1:inspect(Path(sys.argv[1]),Path(sys.argv[2]))
    verify()
