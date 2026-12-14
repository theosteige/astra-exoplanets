"""Public DataCite bibliographic searches by instrument and RV topic. No external data files."""
from pf_inventory import *
TERMS=['"Planet Finder Spectrograph"','"Magellan PFS"','"PFS" AND "radial velocities"','"MAROON-X" AND "radial velocities"','"Habitable-zone Planet Finder" AND "radial velocities"','"IRD" AND "radial velocities"','"NEID" AND "radial velocities"','"EXPRES" AND "radial velocities"','"HARPS-N" AND "radial velocities" AND ("M dwarf" OR "M-dwarf")','"KPF" AND "radial velocities"','"SPIRou" AND "radial velocities"','"CARMENES" AND "radial velocities" AND ("release" OR "survey")']
def run():
    out=F/'datacite.jsonl';seen={x['term'] for x in map(json.loads,out.read_text().splitlines())if x.get('status')==200}if out.is_file()else set()
    for term in TERMS:
        if term in seen:continue
        opts={'query':term,'resource-type-id':'dataset','page[size]':'100','fields[dois]':'titles,publicationYear,publisher,doi'}
        info,b=get('https://api.datacite.org/dois',opts,30)
        if info.get('status')==429:raise RuntimeError('rate limit')
        rows=[]
        if info.get('status')==200:
            a=json.loads(b);info['n']=a['meta']['total']
            for r in a['data']:
                z=r['attributes'];rows.append(dict(doi=r['id'],title=z['titles'][0]['title'][:350],year=z.get('publicationYear'),publisher=z.get('publisher')))
        print(term,info.get('status'),info.get('n'),len(rows),flush=True)
        with out.open('a')as f:f.write(json.dumps(dict(info,term=term,results=rows),sort_keys=True)+'\n')
        time.sleep(1.5)
if __name__=='__main__':run()
