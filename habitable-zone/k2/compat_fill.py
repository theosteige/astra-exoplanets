"""Resolve legacy image-header serialization without changing registration or extraction."""
import io,sys,json,re
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS
import fill_access as a

HERE=a.OUT
ADD=HERE/'compatibility.json'
HEAD=HERE/'headers.json'
AUTH=HERE/'compatibility_authorized.json'
ORIGINAL=a.pixels


def verify(b,request):
    """Require a previous 15x15 control, retaining all three header forms."""
    t,s=request['tic'],request['sector']
    assert request['side']==15
    entry,=[r for r in a.roster()[4] if (r['tic'],r['sector'])==(t,s)]
    assert request==dict(entry,side=15)
    assert len(b)==entry['bytes'] and a.sha(b)==entry['sha256']==a.PIXELS[t,s]
    data,info=ORIGINAL(b,request)
    assert all(info[k]==entry[k] for k in ('samples','quality0','cadence_days'))
    with fits.open(io.BytesIO(b),memmap=False)as h:
        ext=h[2].header
        whole=a.sha(ext.tostring().encode())
        model=a.sha(WCS(ext,naxis=2).to_header().tostring().encode())
    stable=info['physical']['wcs']
    physical=dict(info['physical'],wcs=whole)
    assert physical==entry['physical']
    check,=[r for r in json.loads((HERE/'control_verify.json').read_bytes()) if (r['tic'],r['sector'])==(t,s)]
    assert info['physical']==check['current']
    proof=dict(tic=t,sector=s,full_file=a.sha(b),physical=physical,
               stripped_header=stable,parsed_wcs=model,raw_header=whole,
               x=info['col_stamp'],y=info['row_stamp'],
               samples=info['samples'],quality0=info['quality0'],cadence_days=info['cadence_days'])
    return data,dict(info,physical=physical,stripped_header=stable,parsed_wcs=model),proof


def adapter(b,r):
    if r['side']==7:return ORIGINAL(b,r)
    data,info,proof=verify(b,r)
    assert proof in json.loads(HEAD.read_bytes())
    return data,info


def check(addendum):
    assert a.sha(ADD.read_bytes())==addendum
    for name,h in json.loads(ADD.read_bytes()).items():
        assert a.sha(Path(name).read_bytes())==h,name


def main():
    if not __debug__:raise RuntimeError('Checks require Python assertions')
    addendum,digest,stage,root=sys.argv[1:]
    root=Path(root)
    if stage=='--catalogue':
        a.authorize(digest,online=False)
        rows=[]
        for entry in a.roster()[4]:
            path=root/'external_pixels'/str(entry['tic'])/(str(entry['sector'])+'.fits')
            rows.append(verify(path.read_bytes(),dict(entry,side=15))[2])
        assert len(rows)==5
        a.save(HEAD,rows)
        return
    check(addendum)
    a.pixels=adapter
    if stage=='--check':
        a.authorize(digest,online=False)
        assert sum(1 for _ in a.control_pixels(root))==5
        print('Verified exact prior control files, channels and three header digests')
        return
    permit=json.loads(AUTH.read_bytes())
    assert permit['registration']==digest and permit['compatibility']==addendum
    assert re.fullmatch('[0-9a-f]{40}',permit['private_remote'])
    assert permit['clearance']=='discovery'
    a.authorize(digest,online=stage=='--restore')
    if stage in ('--restore','--offline'):a.restore(root)
    elif stage=='controls':
        import fill_search
        fill_search.controls(root)
    else:raise ValueError(stage)


if __name__=='__main__':main()
