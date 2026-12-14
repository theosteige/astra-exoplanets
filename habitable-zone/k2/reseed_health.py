"""Coverage accounting conditional on signed C5+C18 discovery visits."""
import sys,json
from collections import Counter
import numpy as np
import pandas as pd
from reseed_data import FOLD,sha,authorize,data
from return19_score import MASK_ALLOW
from reseed_search import persist


def main(seal):
    stars=authorize(seal)
    report=json.loads((FOLD/'scan.json').read_bytes())
    assert report['lock']==seal
    assert sha((FOLD/'inventory.csv').read_bytes())==report['files']['inventory.csv']
    inv=pd.read_csv(FOLD/'inventory.csv')
    measures=[]
    for e,r in stars.items():
        y=data(e)
        for c,d in y.items():
            row=inv[(inv.epic==e)&(inv.campaign==c)].iloc[0]
            q=d['SAP_QUALITY'].astype(int)
            t=d['TIME'];u=d['PDCSAP_FLUX'];v=d['SAP_FLUX']
            w=np.isfinite(t+u+v)&(u>0)&(v>0)
            pos=w&np.isfinite(d['POS_CORR1']+d['POS_CORR2'])
            n=Counter(q[w])
            tests={}
            for value in [16,128,8192,131072,262144,524288,1048576]:
                tests['flag_'+str(value)]=int(sum(w&((q&value)!=0)))
            measures.append(dict(epic=e,control=r.control,campaign=c,retained=int(row.fit),segments=int(row.segments),
                scanned=bool(row.eligible),raw=len(q),both=sum(w),position=sum(pos),
                clean=sum(pos&(q==0)),primary=sum(pos&((q&~MASK_ALLOW)==0)),catalog_default=sum(pos&((q&1130799)==0)),
                flag_mode=n.most_common(1)[0][0]if n else None,**tests))
    persist('quality.csv',measures)
    x=pd.DataFrame(measures)
    print(x.groupby(['campaign','scanned'])[['both','position','primary','clean','catalog_default']].median().to_string())
    print('Science pairs scanned',len(x[x.scanned&~x.control])//2)
    print('No usable segment')
    print(x[x.retained==0][['epic','campaign','position','primary','clean','catalog_default','flag_mode']].to_string(index=False))


if __name__=='__main__':main(sys.argv[1])
