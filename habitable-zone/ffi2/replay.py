"""Re-evaluate a completed prediction. Never evaluates unnamed or unreported directions.

Run after build.sh and phase_test.sh. Use --online only for already completed
targets to fetch previously evaluated public pixels and verify scientific bytes.
"""
from reserve import score,brief,decode,endpoint,sha,read,H,V
from pathlib import Path
from types import SimpleNamespace
import argparse,requests,sys,hashlib
import numpy as np
def digest(buf):
    return hashlib.sha256(buf).hexdigest()
def compare(ref,got,path='stats'):
    if isinstance(ref,dict):
        assert isinstance(got,dict)
        got={str(k):v for k,v in got.items()}
        assert set(ref)==set(got),(path,set(ref)^set(got))
        for k,x in ref.items():compare(x,got[k],path+'.'+k)
    elif isinstance(ref,list):
        assert len(ref)==len(got)
        for i,(x,y)in enumerate(zip(ref,got)):compare(x,y,path+f'[{i}]')
    elif isinstance(ref,float):
        if not np.isclose(ref,got,rtol=5.e-7,atol=1.e-8):raise ValueError((path,ref,got))
    elif ref!=got:raise ValueError((path,ref,got))
def load(g,online=False):
    plan=H/f'{g}.json';test=V/f'{g}_result.json';attempt=V/f'{g}_attempt.json'
    assert plan.is_file() and test.is_file()and attempt.is_file()
    ref=read(test);q=read(plan);proof=read(attempt)
    assert sha(plan)==ref['forecast']==proof['digest']==plan.with_suffix('.sha256').read_text().split()[0]
    assert ref['source_id']==g==proof['source_id']==q['source_id']
    assert ref['tic']==q['tic']and proof['remote_verified']and ref['commit']==proof['commit']
    assert q['utc']<proof['utc']<ref['utc']
    for key,d in q['hashes'].items():
        if key in ['cutout.py','profile_kernel.cpp','diagnose.py','clocks.py','scan.py','normalize.py','photometry.py','protocol.py','reserve.py','phase_test.sh','phase_grid.cpp','build.sh','TEST_RULE.md']:
            assert sha(key)==d,key
    arrays={};star=SimpleNamespace(**q['star']);dates=[]
    assert {a['sec']for a in q['tests']}==set(map(int,ref['visits']))
    assert max(z['sec']for z in q['discovery'])<min(z['sec']for z in q['tests'])
    for spec in q['tests']:
        s=spec['sec'];row=ref['visits'][str(s)]
        assert row['role']=='R'and row['forecast']==sha(plan)and row['g']==g
        assert spec['url']==row['url']==endpoint(star,s)
        assert proof['utc']<=row['requested']<=ref['utc']
        if row.get('failed'):continue
        if online:
            b=requests.get(spec['url'],timeout=(15,175));b.raise_for_status()
            data,meta=decode(b.content,star,s,spec['cam'],spec['ccd'])
            if meta['science_sha256']!=row['science_sha256']:
                raise ValueError(('Science bytes changed',g,s,meta['science_sha256'],row['science_sha256']))
            arrays[s]=data
            print('PUBLIC',g,s,meta['science_sha256'],flush=True)
        else:
            p=V/f'{g}_{s}.npz'
            assert sha(p)==row['sha256']
            with np.load(p)as h:arrays[s]={k:a for k,a in h.items()}
    result=score(q,arrays)
    compare(ref['stats'],result)
    brief(result,q['tic'])
    print('REPRODUCED',g,q['tic'],'public'if online else'cached','passed',result['passed'],flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions enabled')
    p=argparse.ArgumentParser()
    p.add_argument('source',nargs='*',type=int)
    p.add_argument('--online',action='store_true')
    args=p.parse_args()
    entries=args.source or [int(f.stem.split('_')[0])for f in sorted(V.glob('*_result.json'))]
    if not entries:raise SystemExit('No completed predictions in this directory')
    for g in entries:load(g,args.online)
