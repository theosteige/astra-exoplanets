"""K2-only fixed-intermediate-event falsification of discovery clocks."""
from pathlib import Path
from kb_series import K,load,star,Row,original
from kb_inventory import write
import triage, json, math
import numpy as np
def inspect(e,r,x):
    h=star(e);n=round(r['p']/x.p)
    if not (2<=n<=200 and abs(r['p']/(x.p*n)-1)<.0035):return
    p=r['p']/n
    sff,pdc,_,_,_=load(e,unmask=x.p,onlyk=True)
    h0=Row(epoch=r['epoch'],p=p,hours=r['hours'],depth=r['depthgp'],sign=r['sign'])
    out=dict(epic=e,tic=h.tic,known=x.name,mode=r['mode'],P_catalog=x.p,P_trial=r['p'],epoch=r['epoch']+2457000,sign=int(r['sign']),rank=r['rank'],multiple=n,
             P_intermediate=p,catalog_epoch=x.e+2457000.,catalog_phase_distance_hours=abs(math.remainder(h0.epoch-x.e,x.p))*24.)
    for label,seq in [('sff',sff),('pdc',pdc)]:
        g=triage.assess(seq,h0)
        single=[y for y in json.loads(g.get('details','[]'))if y['n']%n!=0]
        out[label+'_n']=len(single)
        out[label+'_additional_gt2']=sum(y['z1']>2. for y in single)
        out[label+'_additional_ll']=sum(y['dln']for y in single)
        out[label+'_all_z']=g.get('zc',0)
        out[label+'_zlist']=' '.join('%.2f'%y['z1']for y in single)
    return out
def run():
    out=[]
    for f in sorted((K/'discovery').glob('*.json')):
        e=int(f.stem);seen=set()
        for r in json.loads(f.read_bytes())['screen']:
            if not r['pass_screen']:continue
            for x in sorted(original()[e],key=lambda k:not k.default):
                k=(x.name,round(r['p']/x.p),r['sign'])
                if k in seen:continue
                q=inspect(e,r,x)
                if not q:continue
                seen.add(k);out.append(q)
                print(x.name,r['mode'],round(r['p'],5),q['multiple'],round(q['P_intermediate'],6),q['sff_n'],q['sff_additional_gt2'],q['sff_zlist'],q['pdc_zlist'],round(q['sff_additional_ll'],2),round(q['pdc_additional_ll'],2),flush=True)
    if out:write('alias.csv',out)
if __name__=='__main__':run()
