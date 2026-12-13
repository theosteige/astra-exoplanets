"""Perform the same initial ranking cuts on each new block of two-minute stars."""
from stage_one import *
def shortlist(folder,outname='ranking.csv',rating=5.98,two=6.5):
    s=root/'survey'; d=root/'reports'
    prior=set()
    for f in d.glob('*/triggers.json'):
        if f.parent.name!=folder:prior.update(rec['tic']for rec in json.loads(f.read_bytes())['trials'])
    rows=[]
    with (s/outname).open()as f:
        for r in csv.DictReader(f):
            t=int(r['tic'])
            if t in prior or r['sign']!='1':continue
            prior.add(t)
            def x(k):return float(r[k])
            # Includes broad shape, diluted and two-event candidates for review.
            main=x('rating')>=rating and x('p_n')>=3 and x('p_drop')>=3.65
            pair=x('rating')>=two and x('p_n')==2 and x('p_drop')>=4.6 and x('p_chi')<1.9
            if (main or pair) and min(x('s_z'),x('q_z'))>4.05 and x('p_rms')<1.64 and x('p_chi')<2.8 and x('p_worst')>-.25 and x('p_peak')<10. and .33<x('rp')<2.70 and .19<x('flux')<1.56 and r['harmonic']=='False':
                rows.append(t)
    print('n',len(rows),flush=True)
    if rows:
        print(' '.join(map(str,rows)),flush=True)
        (s/(folder+'.txt')).write_text(' '.join(map(str,rows))+'\n')
        select(rows,folder)
if __name__=='__main__':shortlist(sys.argv[1])
