"""Demonstrate a competing pair in simulated data without using a sky observation."""
from reseed_mock import NS,simulated
from reseed_search import DEST,observed,search,anchors,matches,score,pd
from reseed_catalog import save
from coherent_data import offline
import sys


def main():
    sys.addaudithook(offline)
    r=NS(epic=246900000,tid='synthetic',prv=17.,prg=24.,pem=69.,r=.32,mass=.31,dur_h=2.4,lum=.015,control=False)
    raw,inj=simulated(r,26.61691,.088,1290.,50573)
    prior=pd.read_csv(DEST/'earlier_surveys.csv.gz')
    output=[]
    for sg in (1,-1):
        sets={k:observed(raw,k,{c:sg*v for c,v in inj.items()})for k in ('PDC','SAP','bare','clean')}
        hits,diag=search(r,sets['PDC']);anchors(hits)
        for h in hits:
            if h['rank']>12 or not(.135<=h['radius']<=3.15):continue
            item,events=score(r,h,sets,prior)
            ok=bool(sg==h['sign']and matches(h,26.61691,2313.839,.088))
            row={k:item[k]for k in ('sign','events','rank','rating','period','PDC_z','SAP_z','passed','metric')}
            output.append(dict(injected_sign=sg,match=ok,**row))
    df=pd.DataFrame(output)
    print(df[df['match']|df.passed].round(3).to_string(index=False))
    save('alias_mock.csv',df)


if __name__=='__main__':main()
