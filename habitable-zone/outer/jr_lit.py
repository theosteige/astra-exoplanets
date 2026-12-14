"""DOI and bibliographic search for recent instrument and monitoring releases. No exposures."""
from nv_base import *
import sys
J=Path('novelrv')
GROUPS={
 'rotation':[
   '("young" OR "moving group" OR "pre-main-sequence") AND ("M dwarf" OR "M-type" OR "low-mass stars") AND ("rotation" OR "radial velocity")',
   '("M dwarfs" OR "M-dwarfs") AND ("spectropolarimetry" OR "Doppler imaging" OR "spectropolarimetric")',
   '("cool dwarfs" OR "M dwarfs" OR "low-mass stars") AND ("activity indicators" OR "chromatic index" OR "rotational modulation")',
   '("young stars" OR "young planets") AND ("SPIRou" OR "iSHELL" OR "HARPS-N" OR "HARPS" OR "HPF" OR "RVs")',
   '("M dwarfs" OR "low-mass stars" OR "very low mass") AND ("NIRPS" OR "CRIRES" OR "SOYSS" OR "SPIRou" OR "HPF" OR "iSHELL")'],
 'instrument':[
   '("MAROON-X" OR "MAROONX" OR "MAROON X" OR "MARROON-X") AND (planet OR planets OR velocities OR dwarf)',
   '("NIRPS" OR "NIRPS-GTO") AND (exoplanet OR planet OR planets OR velocities)',
   '("IRD-SSP" OR "Subaru IRD" OR "IR-Doppler" OR "IR Doppler" OR "InfraRed Doppler") AND (velocity OR planet OR planets OR velocities)',
   '("TRES" OR "CHIRON" OR "HPF" OR "Habitable Zone Planet Finder") AND ("M dwarf" OR "M dwarfs" OR "M-dwarf")',
   '("KPF" OR "Keck Planet Finder" OR "MARVEL" OR "EXPRES" OR "EXPRESS") AND ("radial velocities" OR "planet search")',
   '("SOPHIE" OR "SOPHIE+" OR "ESPRESSO" OR "HADES") AND ("red dwarf" OR "M dwarfs" OR "M-dwarfs")',
   '("IRD" OR "IRTF" OR "IGRINS" OR "NIRSPEC" OR "iSHELL" OR "GIANO" OR "GIANO-B" OR "GIARPS") AND ("radial velocity" OR "radial velocities" OR "planet search")'],
 'joint':[
   '("near-infrared" OR "near infrared" OR "NIR") AND ("optical" OR "visible") AND ("radial velocities" OR "planet search") AND (star OR stars OR dwarfs OR dwarf)',
   '("HARPS-N" OR "CARMENES" OR "MAROON-X" OR "NEID") AND ("SPIRou" OR "IRD" OR "NIRPS" OR "HPF")',
   '("radial velocities" OR "RVs") AND ("nearby M" OR "late-type dwarfs" OR "late M" OR "red dwarfs" OR "slow rotators" OR "mid-M")',
   '("radial velocities" OR "RVs") AND ("CARMENES" OR "SPIRou" OR "NIRPS" OR "MAROON X")',
   '("Doppler" OR "rv time series" OR "radial velocities") AND ("co-add" OR "template matching" OR "line-by-line") AND (planet OR stars OR planets OR "activity")',
   '("spectral disentangling" OR "chromatic RVs" OR "telluric removal" OR "RV extraction") AND ("radial velocity" OR "radial velocities" OR "Doppler")']}
def datacite():
    q=J/'datacite.jsonl'
    old={r['term']for r in map(json.loads,q.read_text().splitlines())}if q.exists()else set()
    for g,terms in GROUPS.items():
        for term in terms:
            if term in old:continue
            p=dict(query=term+' AND publicationYear:[2023 TO 2026]',**{'resource-type-id':'dataset','page[size]':'100','fields[dois]':'titles,publicationYear,publisher,doi,relatedIdentifiers'})
            d,b=get('https://api.datacite.org/dois',p,35);r=[]
            if d.get('status')==429:raise RuntimeError('cooldown')
            if d.get('status')==200:
                vals=json.loads(b);d['total']=vals['meta']['total']
                for t in vals['data']:
                    x=t['attributes']
                    r.append(dict(doi=t['id'],title=x['titles'][0]['title'][:380],year=x['publicationYear'],publisher=x['publisher'],related=' '.join(z['relatedIdentifier']for z in x.get('relatedIdentifiers',[])if z.get('relatedIdentifierType')in ['DOI','bibcode'])))
            with q.open('a')as f:f.write(json.dumps(dict(d,group=g,term=term,rows=r),sort_keys=True)+'\n')
            print(g,len(old),d.get('status',d.get('error')),d.get('total'),len(r),flush=True)
            old.add(term);time.sleep(1.35)
    rows={t['doi']:t for v in map(json.loads,q.read_text().splitlines())for t in v['rows']}
    known={r['doi']for r in read('xm/cite.csv')}
    write(J/'datacite.csv',[dict(prior=int(r['doi']in known),**r)for r in rows.values()])
    print('records',len(rows),'new',len(set(rows)-known))
if __name__=='__main__':
    if (J/'time_lock.json').exists():raise ValueError('sealed')
    datacite()
