"""Final consistency checks for a directory or an exported release ZIP.

Uses the Python standard library and Poppler (pdftotext, pdfinfo).
Does not import the numerical analysis or execute code from a ZIP.
"""
import argparse,csv,gzip,hashlib,json,re,subprocess,tempfile,zipfile
from pathlib import Path
BASE=Path(__file__).resolve().parents[1]
def require(x,why):
    if not x:raise ValueError(why)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def identical(first,second,items):
    for s in sorted(items):require(sha(first/s)==sha(second/s),'different '+s)
def csv_rows(p):
    with p.open()as f:return list(csv.DictReader(f))
def check_tree(d,reference=None,calibration=None,proof=False):
    files=[x for x in d.rglob('*') if x.is_file()and '__pycache__'not in x.parts]
    require(not any(p.is_symlink()for p in d.rglob('*')),'symlink')
    if not proof:
        h=d/'SHA256SUMS'
        rows=[x.split('  ',1)for x in h.read_text().splitlines()]
        expected={b:a for a,b in rows}
        require(len(expected)==len(rows),'duplicate digest path')
        present={p.relative_to(d).as_posix():sha(p)for p in files if p!=h}
        require(expected==present,'manifest differs from release '+str(set(expected)^set(present))[:190])
        print('Verified',len(present),'SHA-256 digests and complete file inventory')
    if reference:
        items={p.relative_to(d).as_posix()for p in files}
        identical(d,reference,items)
        print('All files match the reference directory')
    for md in d.rglob('*.md'):
        for target in re.findall(r'\]\(([^\s)]+)\)',md.read_text()):
            if target.startswith(('https://','http://','#')):continue
            path=(md.parent/target.split('#')[0]).resolve()
            if proof and path.name=='TOI-2215.pdf':continue
            # Protocols are historical source notes and can mention parent project paths.
            if md.parent.name=='protocols':continue
            require(path.is_relative_to(d.resolve())and path.exists(),'link in '+md.name+' '+target)
    v=d/'validation';s=csv_rows(v/'summary.csv');cases=csv_rows(v/'cases.csv');seeds=csv_rows(v/'integrations.csv')
    require(len(s)==len(cases),'case count')
    if not proof:require(len(cases)==45 and len(seeds)==218,'incomplete probability table')
    require(len({(r['config'],r['seed'])for r in seeds})==len(seeds),'integration duplicate')
    require(sum(int(r['planned'])for r in cases)==len(seeds),'run count')
    total=sum(int(r['N'])*int(r['planned']) for r in cases)
    if not proof:require(total==223400000,'draw count')
    seen={}
    with gzip.open(v/'branches.csv.gz','rt')as f:
        for r in csv.DictReader(f):
            where=(r['config'],r['trial'])
            seen[where]=seen.get(where,0.)+float(r['prob'])
    require({(r['config'],r['seed'])for r in seeds}==set(seen),'branch coverage')
    require(all(abs(n-1.)<1e-10 for n in seen.values()),'non-normalized')
    planned=set()
    for file in ['batch_ap.txt','batch_joint.txt']:
        for spec in (v/file).read_text().splitlines():
            cfg=spec.replace(':','_')
            replicas,seed=map(int,spec.split(':')[-2:])
            planned.update((cfg,str(i))for i in range(seed,seed+replicas))
    custom={pair for pair in seen if not pair[0].startswith('spoc_')}
    require(custom<=planned if proof else custom==planned,'planned seeds')
    if not proof:
        require(len(planned)==164,'incomplete plans')
        nearby=csv_rows(v/'nearby.csv')
        for case in s:
            region=[r for r in nearby if r['config']==case['config']]
            require(abs(sum(float(r['contribution']) for r in region)-float(case['NFPP']))<1e-11,'neighbor totals')
    print(len(s),'cases,',len(seeds),'integrations,',total,'nominal draws')
    physical=[r for r in seeds if r['config'].startswith(('core','outer'))and
              not r['config'].endswith(('257299','258299'))]
    require(len(physical)==154 and all(float(r['FPP'])<.01 and float(r['NFPP'])<.001 for r in physical),'sensitivity')
    stats=json.loads((d/'evidence.json').read_text())
    require(stats['physical']['runs']==len(physical)and stats['draws']==total,'note count')
    if not proof:require(not stats['draft']and 'pending'not in stats['table'],'unfinished sensitivity table')
    if calibration:
        both=lambda a:{(r['phot'],r['field'],r['host'],r['stars'])for r in a}
        require(both(cases)==both(csv_rows(calibration/'validation/cases.csv')),'field configurations differ')
        common={'camera.py','rerun_tr.py','audit.py','requirements-triceratops.txt'}
        common.update('validation/'+r['stars']for r in cases)
        common.update('validation/fit_'+r['phot']+'.json'for r in cases)
        common.update(p.relative_to(d).as_posix()for p in (d/'inputs/camera').iterdir() if p.is_file())
        identical(d,calibration,common)
        print('Camera inputs identical for',len(both(cases)),'distinct fields')
    chart=d/'figures/visits.html'
    visits=json.JSONDecoder().raw_decode(chart.read_text().split('const d=',1)[1])[0]
    require(visits==json.loads((d/'figures/visit_data.json').read_text()),'visit graph')
    raw=json.JSONDecoder().raw_decode((d/'figures/archive-controls.html').read_text().split('const data=',1)[1])[0]
    for key,block in raw.items():
        for source in ['time','detector']:
            z=[x for x in csv_rows(d/'checks/phase'/('qlp_'+source+'.csv')) if x['field']==key]
            if source=='time':z=[x for x in z if x['comparable']=='True']
            a=([block['target']]if source=='detector'else [])+block[source]
            require(len(z)==len(a)==(364 if source=='time'else 65),'graph length')
            for r,m in zip(z,a):
                require(m[1:]==[round(float(r[n]),3) for n in ('first','second','mean')],'plotted depth')
    if not proof or (d/'figures/sensitivity.html').exists():
        fig=(d/'figures/sensitivity.html').read_text()
        chart=json.JSONDecoder().raw_decode(fig.split('const cases=',1)[1])[0]
        require([a['id']for a in chart]==[r['config']for r in s],'chart order')
        for a,r in zip(chart,s):
            trials=[z for z in seeds if z['config']==r['config']]
            require(a['stored']==[int(z['seed'])for z in trials],'listed seeds')
            for metric in ['FPP','NFPP']:
                require(a[metric]==[float(z[metric])for z in [r]+trials],'plotted probabilities')
        print('Checked every probability and seed in the sensitivity figure')
    print('Markdown links and interactive figures match packaged data')
    f=d/('proof.pdf'if proof else 'TOI-2215.pdf')
    info=subprocess.check_output(['pdfinfo',str(f)],text=True)
    require(re.search(r'^Pages:\s+12$',info,flags=re.M),'PDF pagination')
    content=subprocess.check_output(['pdftotext','-layout',str(f),'-'],text=True)
    pages=[p for p in content.split('\f')if p.strip()]
    require(len(pages)==12 and min(len(p.split())for p in pages)>210,'short page')
    if not proof:
        require(not re.search(r'\b(?:draft|pending|TBD|TODO)\b|still in progress|\uFFFD',content,re.I),'unfinished copy')
    for term in ['14.24516767','2459044.13866','425561347','2.62 Earth radii','1.317%',
                 '0.0931%','0.0829%','0.0387%','0.226%','0.00000712%','0.000959%','1,284','1,178','7.00 Jupiter','2.01 Jupiter']:
        require(term in content,'missing note value '+term)
    if not proof:
        for cell in stats['table']:
            if cell.endswith('%'):require(cell in pages[8],'missing table value '+cell)
    print('Verified PDF pagination, key results and sensitivity table')
def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('release',type=Path,nargs='?',default=BASE/'release/TOI-2215')
    a.add_argument('--reference',type=Path)
    a.add_argument('--calibration',type=Path)
    a.add_argument('--proof',action='store_true')
    args=a.parse_args()
    if args.release.is_dir():
        check_tree(args.release,args.reference,args.calibration,args.proof)
        return
    with zipfile.ZipFile(args.release)as z,tempfile.TemporaryDirectory()as t:
        names=z.namelist()
        require(len(names)==len(set(names))and sum(v.file_size for v in z.infolist())<100_000_000,'unexpected archive')
        require(all((Path(t)/n).resolve().is_relative_to(Path(t).resolve())for n in names),'unsafe ZIP path')
        require(z.testzip() is None,'corrupt ZIP')
        z.extractall(t)
        check_tree(Path(t),args.reference,args.calibration,args.proof)
        print('Verified ZIP',sha(args.release))
if __name__=='__main__':main()
