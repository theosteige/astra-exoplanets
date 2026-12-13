"""Extract auditable supporting data for the empirical companion test."""
from pathlib import Path
import hashlib,io,csv,gzip,json,datetime,re,xml.etree.ElementTree as ET
import requests
U='https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt'
D='https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?locstr=286.073115744%20-32.354282196%20equ%20J2000'
HERE=Path('release/TOI-2215')
def get(f,url):
    h=Path('logs')/f
    if not h.exists():
        a=requests.get(url,timeout=(20,90))
        a.raise_for_status()
        h.write_bytes(a.content)
    return h
def stamp(h,url):
    return dict(url=url,sha256=hashlib.sha256(h.read_bytes()).hexdigest(),
                observed=datetime.datetime.fromtimestamp(h.stat().st_mtime,datetime.timezone.utc).isoformat())
def save(name,rows):
    with (HERE/'inputs'/name).open('w')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
if __name__=='__main__':
    f=get('mam425.txt',U);d=get('425dust.xml',D)
    b=f.read_text(encoding='latin-1')
    assert '# Version 2022.04.16'in b and 'R_Rsun'in b and 'M_G'in b
    table=[]
    for line in b.split('#SpT',2)[-1].splitlines():
        if line.startswith('#SpT'):break
        a=line.split()
        if len(a)<29 or not re.fullmatch(r'[AFGKML][0-9](\.[0-9])?V',a[0]):continue
        try:t,r,g=float(a[1]),float(a[6]),float(a[13])
        except ValueError:continue
        if 2000<=t<=10000:table.append(dict(spectral_type=a[0],kelvin=int(t),radius_solar=r,M_G=g))
    assert len(table)>=40 and len({r['spectral_type']for r in table})==len(table)
    save('dwarf_calibration.csv',table)
    h=ET.parse(d).getroot()
    assert h.get('status')=='ok'
    reddening={k:float(h.find('.//refPixelValue'+k).text.strip().split()[0]) for k in ['SandF','SFD']}
    g=Path('data/gaia/dr4_425561347_125.csv.gz')
    key=json.loads(g.with_suffix('.gz.json').read_text())
    stars={6756796546685748864:'target',6756796546685750272:'north',6756796546689632128:'southeast',
           6756796512326012160:'reference',6756796512319867648:'ref_neighbor'}
    fields='source_id ra dec ref_epoch phot_g_mean_mag phot_g_mean_flux_over_error phot_bp_n_obs phot_rp_n_obs parallax parallax_error tentative_parallax_bias pmra pmdec ruwe ipd_gof_harmonic_amplitude teff ap_origin logg ag'.split()
    selected=[]
    for r in csv.DictReader(gzip.open(g,'rt')):
        i=int(r['source_id'])
        if i in stars:selected.append(dict(name=stars[i],**{k:r[k]for k in fields}))
    assert len(selected)==5
    save('dwarf_field.csv',selected)
    extra=stamp(g,key['url']);extra['sha256']=hashlib.sha256(gzip.decompress(g.read_bytes())).hexdigest()
    extra['format']='uncompressed CSV'
    provenance=dict(sequence=stamp(f,U),version='2022.04.16',credit='Pecaut & Mamajek (2013), updated table by Eric Mamajek',
                    foreground=stamp(d,D),map_pixel_E_BV=reddening,gaia=extra)
    (HERE/'inputs/dwarf_sources.json').write_text(json.dumps(provenance,indent=2)+'\n')
    (HERE/'checks/colours/synthetic.csv').write_bytes(Path('results/tic425561347/colours/synthetic.csv').read_bytes())
    print('Calibration rows',len(table),'Gaia stars',len(selected),'Total map E(B-V)',reddening)
