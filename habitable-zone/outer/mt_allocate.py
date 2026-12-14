"""Lock TESS exposure roles for a fresh search on the MEarth parent sample."""
from mt_tiles import *
from mt_fetch import verify
def assign():
    if SL.exists():raise FileExistsError(SL)
    idx=readcsv(MT/'inventory.csv');catalog=readcsv(MT/'options.csv')
    f=complete();d=defaultdict(list)
    for r in idx:
        t=r['tic'];s=int(r['sector'])
        if r['method']!='2min':
            if (t,s)not in f:continue
            r['method'],r['file']=f[t,s]
        d[t].append(r)
    stars=[];all_files=[];skipped=[]
    for row in catalog:
        t=row['tic'];group=t
        if t in {'76349243','76349247'}:group='76349243'
        a=d[t];short=[v for v in a if v['method']=='2min'];other=[v for v in a if v['method']!='2min']
        if row['course']=='opened':
            if not other:
                skipped.append(dict(tic=t,reason='No useful independent sector'));continue
            assert all(v['previous']for v in short)
            hold=0
        else:
            assert not any(v['previous']for v in short)
            # Keep both endpoints to reduce the extrapolation uncertainty.
            # The central reserve is deterministic and independent of all flux.
            hold=max(0,min(len(short)-2,round(.30*len(a))-len(other)))
            if not other and hold<1:hold=1
            if len(short)-hold<2 or not hold+len(other):
                skipped.append(dict(tic=t,reason='Reduced baseline before discovery'));continue
        j=(len(short)-hold)//2
        reserved=set(v['sector']for v in short[j:j+hold])
        stars.append(dict(**row,field=group,discovery=len(short)-hold,test=len(other)+hold))
        for v in a:
            role='reserve'if v['method']!='2min'or v['sector']in reserved else'discovery'
            if v['previous']and role!='discovery':raise ValueError('overlap')
            all_files.append(dict(**v,role=role,field=group))
    # Calibration stars already observed. Retain their published comparison
    # periods only. LHS 1140 b also supplies an HZ blind-search calibration.
    archive=getcsv('derived/tess_files.csv')
    comp=[q for q in archive if q['role']=='retrospective' and (q['tic']!='410153553' or int(q['sector'])in {1,27,67})]
    receipts={(r['tic'],r['sector']):r for r in getcsv('test/receipt.csv.gz')}
    for r in comp:
        prev=receipts[r['tic'],r['sector']]
        all_files.append(dict(tic=r['tic'],sector=r['sector'],method='2min',file=r['file'],camera='',ccd='',x='',y='',stamp=r['stamp'],previous='test',previous_sha256=prev['archive_sha256'],role='calibration',field=r['tic']))
    sets=defaultdict(set)
    for v in all_files:sets[v['field'],v['sector']].add(v['role'])
    if any(len(s)!=1 for s in sets.values()):raise ValueError('common-field sectors cannot have conflicting roles')
    # Explicit further check against all earlier TESS exposures, including
    # epochs of close companions that were not selected for this stage.
    science={q['tic']:q for q in getcsv('stars.csv.gz')}
    old=json.loads((MT/'guard.json').read_bytes())['old']
    for r in all_files:
        if r['role']!='reserve':continue
        t=r['tic'];s=int(r['sector'])
        for u,k in old:
            if k==s and dist(science[t],science[u])<=guard(science[t],science[u]):raise ValueError(('reserve previously exposed',t,u,k))
    dump('stars.csv',stars);dump('files.csv',all_files);dump('dropped.csv',skipped)
    print('stars',len(stars),'fields',len(set(r['field']for r in stars)),'roles',Counter((r['method'],r['role'])for r in all_files),'dropped',skipped,flush=True)
def seal():
    if SL.exists()or (MT/'input').exists():raise ValueError('previous release')
    assign()
    names=['mt_inventory.py','mt_tiles.py','mt_allocate.py','mt_reserve.py','mt_public.py','mt_fetch.py','me_fetch.py','me_data.py','me_heads.py','me_tess.py','prior_art.py']
    names+=[str(MT/n)for n in ['options.csv','inventory.csv','rejected.csv','guard.json','public.json.gz','coverage.csv','alternates.csv','footprints.json','stars.csv','files.csv','dropped.csv']]
    names+=[str(M/n)for n in ['stars.csv.gz','planets.csv','catalog_hits.csv','known_mask.csv','derived/exofop.csv','derived/tces.csv','derived/tess_files.csv','derived/forecast.csv','extra/files.csv','extra/forecast.csv','test/receipt.csv.gz','extra_test/receipt.csv.gz','verified.json']]
    rows=readcsv(MT/'files.csv')
    now=dict(utc=stamp(),stage='TESS-first discovery after a separate ground-first test',files={f:sha(Path(f).read_bytes())for f in names},
        scope='Retrieve only mt/files.csv discovery 120-second sectors and previously exposed calibration products. No reserve exposure can be opened before a new sealed ephemeris and decision rule. The prior MEarth prediction trial has ended and is unchanged. Previously used TESS data including any other reduction of those photons can never serve as independent checks.',
        independence='Same original MEarth parent roster. Identity and 300 arcsec plus proper motion anti-joins with existing surveys, additional independent footprint cross-check in guard.json and first TESS sector reuse veto. TIC 76349243 and 76349247 share a field and sector roles and cannot independently corroborate one another. TIC 229152539 is dropped for no accessible independent visit away from the detector edge.',
        assignment='All 2 minute products of previously exposed stars are exploratory. On fresh stars, withhold all FFIs and central sectors if needed to obtain approximately 30% held out while preserving both time endpoints and at least two discovery sectors. All unallocated products and instruments remain unavailable. Known short-period planets and eclipses are retrospective controls. No new claim may derive from them.',
        access='Full-frame products were assessed by HTTP HEAD only, or by the TESSCut sector metadata service. A footprint is no guarantee of usable photometry. Exclude QLP sectors 99–104, per the MAST advisory at https://archive.stsci.edu/hlsp/qlp. Source availability projections include alternate reductions and TESSCut sectors when appropriate.',
        priorities='Search optimistic Kopparapu HZ intervals defined by stored stellar estimates, using positive and negative versions of the same template. Archive metadata, 72 raw ExoFOP target JSON records, their file lists, and matching public reports are preliminary screens only. Public TCE and known ephemerides must be checked. All discovery analyses and thresholds are exploratory. Test timing, calibration and multiplicity rules will be sealed separately before any future access.',
        roles=dict(Counter(r['role']for r in rows)),reserved_products=dict(Counter(r['method']for r in rows if r['role']=='reserve')))
    put(SL,(json.dumps(now,sort_keys=True,indent=2)+'\n').encode())
    code=sha(SL.read_bytes());verify(code)
    print(SL,code,len(names),sum(Path(n).stat().st_size for n in names))
if __name__=='__main__':seal()
