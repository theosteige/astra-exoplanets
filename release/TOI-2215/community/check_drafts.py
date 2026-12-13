"""Local content checks for the two unsubmitted drafts. No network actions."""
from pathlib import Path
from importlib.util import spec_from_file_location,module_from_spec
import csv,json,math
import yaml
D=Path(__file__).resolve().parent
PKG=D.parent
ID='tic-425561347-14d245'
HEADER="target|flag|disp|discovery|candname|period|period_unc|epoch|epoch_unc|depth|depth_unc|duration|duration_unc|inc|inc_unc|imp|imp_unc|r_planet|r_planet_err|ar_star|ar_star_err|radius|radius_unc|mass|mass_unc|temp|temp_unc|insol|insol_unc|dens|dens_unc|sma|sma_unc|ecc|ecc_unc|arg_peri|arg_peri_err|time_peri|time_peri_unc|vsa|vsa_unc|tag|group|prop_period|paper|notes"
def check(ok,text):
    if not ok:raise ValueError(text)
def near(x,y,tol,msg):check(abs(float(x)-float(y))<=tol,msg)
def run():
    with (D/'params_planet_20261213_001.txt').open()as f:
        fields,row=list(csv.reader(f,delimiter='|'))
    check('|'.join(fields)==HEADER and len(fields)==len(row)==46,'ExoFOP columns')
    cells=dict(zip(fields,row))
    check(cells['target']=='TIC425561347.02' and cells['disp']=='PC' and
          cells['flag']=='newctoi' and cells['prop_period']=='0','candidate request')
    check(not any(cells[k]for k in ['paper','group','candname','mass','ecc','vsa']),'draft-only fields')
    check(1<=len(cells['notes'])<=120 and cells['tag'],'notes or tag')
    with (PKG/'checks/summary.csv').open()as f:
        fit={r['name']:r for r in csv.DictReader(f)if r['tag']=='rotation'}
    for col,key,dec in [('period','period0',8),('epoch','epoch0',5),('duration','hours0',3),
                        ('inc','inclination0',2),('imp','b0',3),('r_planet','k0',5),
                        ('ar_star','ars0',2),('radius','radius0',2),('sma','au0',4),('depth','depth0',0)]:
        r=fit[key]
        epoch=2457000 if col=='epoch' else 0
        near(cells[col],epoch+float(r['mid']),.501*10**(-dec),col)
        err=col+('_err' if col in ['r_planet','ar_star']else '_unc')
        # The uncertainty column may have fewer decimal places than its estimate.
        digits=6 if col=='period' else dec
        exact=max(float(r['lower']),float(r['upper']))
        check(exact<=float(cells[err])<=exact+10**(-digits),err)
    print('ExoFOP draft matches the joint fit. The mandatory paper URL is blank. Do not upload.')
    base=D/'skydex'
    note=base/'findings'/(ID+'.md')
    _,header,body=note.read_text().split('---',2)
    meta=yaml.safe_load(header)
    check(meta['id']==ID and meta['status']=='candidate' and meta['reported_to']=='not yet','draft status')
    check(1<=len(meta['short_description'])<=120 and meta['claim'] and meta['kind'],'claim')
    check(all(('## '+h+'\n')in body for h in ('Evidence','Measured','Inferred','Confidence','Left out',
                                               'Open questions','Reproduce','Corrections')),'required headings')
    check(meta['viewer']=='data-plot' and meta['viewer_data']['plot']['mode']=='scatter','viewer')
    host='6756796546685748864'
    with (PKG/'checks/scene/astrometry.csv').open()as f:
        star=next(r for r in csv.DictReader(f) if r['source_id']==host)
    for c in ('ra','dec'):near(star[c],meta['coords'][c+'_deg'],1.e-8,c)
    check('Gaia DR4 '+host in meta['identifiers']and 'TIC 425561347'in meta['identifiers'],'host')
    files=meta['reproduce']['files']
    folder=note.parent/'code'/ID
    for item in files:
        dest=(base/item['path']).resolve()
        check(dest.parent==folder and dest.is_file()and dest.stat().st_size<500000,'attached files')
    check({Path(r['path']).name for r in files}=={'measured.json','check.py','sources.json'},'attachments')
    check(json.loads((folder/'sources.json').read_text())==json.loads((PKG/'inputs/sources.json').read_text()),'input mismatch')
    info=spec_from_file_location('quick_measurements',folder/'check.py')
    mod=module_from_spec(info)
    info.loader.exec_module(mod)
    values=mod.run(PKG/'inputs')
    check(values==json.loads((folder/'measured.json').read_text()),'unexpected graph values')
    series=meta['viewer_data']['plot']['series']
    check(len(series)==2 and all(a['points']==values['plot'][key]for a,key in zip(series,('search','early'))),'graph data')
    check(all(len(p)in [2,3]and all(math.isfinite(v)for v in p)for s in series for p in s['points']),'points')
    print('Skydex draft coordinates, attachments, eight usable visits and',sum(len(s['points'])for s in series),'plotted bins match.')
if __name__=='__main__':run()
