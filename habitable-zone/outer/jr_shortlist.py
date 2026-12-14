"""Cross-reference public table titles, earlier metadata and NASA stellar catalog hints."""
from jr_lit import *
from functools import lru_cache
NAMES=r'(?<![A-Za-z0-9])(?:(?:[GT]J|[Gg]l(?:iese)?|LP|HD|LHS|HIP|TOI|K2|EPIC|TIC|Wolf|Ross|BD|G|2MASS[ ]?J|LTT|KOI|LHS|Kepler|LSPM[ ]?J|WASP|HAT[ -]?[PS])[ .-]*\d+(?:[+-]\d+|\.\d{2})?(?:[ ]?[AB])?)(?![0-9])'
ACTIVE=r'AU[ ]?Mic|DS[ ]?Leo|AD[ ]?Leo|AB[ ]?Dor|EV[ ]?Lac|young stars?|young dwarfs?|young M|young planet|pre-main|stellar rotation|flaring dwarf|rotational veloc|rotating M|rotational modulation|M[ -]dwarfs?|low-mass stars|M[ -]type stars?|cool stars|cool dwarf|nearby stars|very low.mass|K[ -]dwarfs?|TRAPPIST|Proxima|Barnard|Teegarden|YZ Cet|Tau Cet'
INST=r'ESPRESSO|HARPS(?:-N)?|SOPHIE|CARMENES|SPIRou|MAROON-X|iSHELL|HIRES|NIRPS|CRIRES|IRD\b|GIARPS|GIANO|HIRES|NEID|TRES\b|FIES|CORA?LIE|HPF\b|KPF\b|PFS\b|APF\b|ESPaDOnS|HIDES|CHIRON|HET\b|EXPRES\b|FOCES|FEROS'
VEL=r'\bRVs?\b|velocity curve|velocity series|radial velocit|Doppler velocit|radial-velocit|velocity variation|Vrad|Doppler measurements|spectroscopic activit|velocity data|spectropolarimetry|activity indices'
PLAN=r"extrasolar|exoplanet|[Ss]uper[- ]?[Ee]arth|sub[- ]?[Nn]eptune|temperate|[Tt]ransiting|planetary system|rocky planet|planet candidate|Earth[- ]?mass"
DENY=r'planetary nebula|RR Lyrae|massive binaries|M31|giant branch|high.mass x.ray|M31|early-type stars|red giant branch|globular|eclipsing binar|Cepheid|white dwarf|galaxy cluster|pulsating|\bSNR\b|Galaxy kinematics|blue stragglers|RAVE star|Be stars|OGLE-|open cluster|T Tauri|\bWASP-\d+[ ]?b\b|hot Jupiter|HAT-P-|giant planet transit|nova[ e]|supernova|LAMOST|TESS Objects of Interest catalog'
def normal(s):return re.sub(r'[^A-Z0-9]','',re.sub('^GL(?:IESE)?[ .-]*(?=\\d)','GJ',s.upper().strip()))
@lru_cache
def priors():
    old={r['path']:r for z in ['xm','yields']for r in read(z+'/catalogs.csv')}
    for p in ['north/viz.jsonl','quiet/viz.jsonl','pfs/viz.jsonl']:
        q=Path(p)
        if q.exists():old.update({x['path']:x for y in map(json.loads,q.read_text().splitlines())for x in y.get('tables',[])})
    return old
def tables():
    q=read('xm/velocities.csv.gz')+[r for f in sorted(J.glob('*.csv.gz'))for r in read(f)if r.get('table_name')]
    return {r['table_name']:r for r in q}
def compile_rows():
    bins=defaultdict(list)
    for s in read('quiet/defaults.csv.gz')+read('north/hosts.csv.gz'):
        for k in ['hostname','tic_id','hd_name','hip_name']:
            if s.get(k):bins[normal(s[k])].append(s)
    c=defaultdict(list);p=priors()
    for path,t in tables().items():
        if path.startswith('J/'):c[path.rsplit('/',1)[0]].append(t)
    rows=[]
    for k,a in sorted(c.items()):
        title=a[0]['res_title'];text=title+' '+' '.join(x['table_description']for x in a)
        if re.search(DENY,title,re.I):continue
        l=k.split('/')
        if len(l)<4 or not l[2].isdigit():continue
        recent=int(l[2])>=dict(zip(['A+A','AJ','ApJ','MNRAS','ApJS','ApJL','PASP','RNAAS'],[664,162,915,500,251,900,130,4])).get(l[1],99999)
        if not recent:continue
        inst=sorted(set(re.findall(INST,text,re.I)))
        names=sorted(set(re.findall(NAMES,text,re.I)))
        hd={s['hostname']:s for y in names for s in bins.get(normal(y.rstrip(' b').strip()),[])}
        masses=[num(s['st_mass'])for s in hd.values()if num(s['st_mass'])>0]
        active=int(bool(re.search(ACTIVE,text,re.I)));vel=int(bool(re.search(VEL,text,re.I)));plan=int(bool(re.search(PLAN,text,re.I)));prior=max([int(num(p.get(x['table_name'],{}).get('n'),0))for x in a]+[0])
        if not any([vel,inst])or not any([names,plan,active]):continue
        cool=int(bool(masses and min(masses)<.65));near=int(bool(re.search('GJ[ .-]*[0-9]|Ross [0-9]|Gliese |LHS |Wolf [0-9]|Barnard|Proxima|YZ Cet|Teegarden|AD Leo|AU Mic',title,re.I)))
        score=4*cool+3*near+2*active+2*vel+min(len(inst),3)+plan
        rows.append(dict(score=score,catalog=k,prior_max=prior,host='|'.join(sorted(hd)),stellar_mass=min(masses)if masses else '',active=active,names='|'.join(names),instruments='|'.join(inst),title=title))
    return sorted(rows,key=lambda x:(-x['score'],x['catalog']))
if __name__=='__main__':
    if (J/'time_lock.json').exists():raise ValueError('prior')
    rows=compile_rows();write(J/'shortlist.csv',rows)
    print(len(rows),sum(r['score']>=6 and not r['prior_max']for r in rows),len(priors()))
