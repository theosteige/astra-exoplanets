"""Static alias and publication screens. No uploaded file is downloaded."""
import gg_public
from nv_base import *
RO=Path('ropes')
def precheck():
    if (RO/'time_lock.json').exists():raise ValueError('locked')
    for star in read(RO/'stars.csv'):
        d=RO/('id'+star['tic']);d.mkdir(exist_ok=True)
        if not(d/'stars.csv').exists():write(d/'stars.csv',[star])
        elif read(d/'stars.csv')!=[star]:raise ValueError('mismatch')
        gg_public.U=d;gg_public.T=star['tic'];gg_public.fop()
        time.sleep(2.1)
    if (RO/'both/corpus.json').exists():raise ValueError('queried')
    both=RO/'both';both.mkdir(exist_ok=True)
    stars=read(RO/'stars.csv')
    tokens=[json.loads((RO/('id'+star['tic'])/'raw_metadata.json').read_bytes())['labels'] for star in stars]
    names=[s for star in stars for s in [star['tic'],star['source_id'],star['tm'],star['aliases']]]
    if not(both/'stars.csv').exists():write(both/'stars.csv',[dict(stars[0],aliases='|'.join(names))])
    if not(both/'raw_metadata.json').exists():jwrite(both/'raw_metadata.json',dict(labels=','.join(tokens)))
    gg_public.U=both;gg_public.reports()
if __name__=='__main__':precheck()
