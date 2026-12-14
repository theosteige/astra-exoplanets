"""Request title and linked identifiers of datasets from the DOI registry. No publisher files."""
from xm_reg import *
TERMS=['"MAROON-X"','"MAROON X" AND (Gemini OR velocity)','"Subaru/IRD" OR "Subaru IRD" OR "infrared doppler"','"Habitable-zone Planet Finder" OR ("HPF" AND ("radial velocity" OR "radial velocities" OR exoplanet))','"HIDES" AND "radial velocities"','"radial velocities" AND "EXPRES"','"Keck Planet Finder"','"ESPRESSO" AND ("M dwarf" OR "M-dwarf") AND ("radial velocity" OR "radial velocities")','("late M dwarfs" OR "late-M dwarfs" OR "ultracool dwarfs") AND ("RV" OR "radial velocities" OR "planet search")','"HARPS-N" AND (HADES OR "M dwarf" OR "M-dwarf")','("CARMENES" OR "SPIRou") AND ("M dwarf" OR "M-dwarf") AND ("velocities" OR "RV")','"LHS 3154" OR "Wolf 1069" OR "GJ 1002"','"LHS 1140" OR "GJ 486" OR "Barnard’s Star" OR "Barnard\'s Star"']
def run():
    dest=XM/'cite.jsonl'
    existing={v['query']for v in map(json.loads,dest.read_text().splitlines())} if dest.exists()else set()
    for i,term in enumerate(TERMS):
        if term in existing:continue
        opt={'query':term,'resource-type-id':'dataset','page[size]':'100','fields[dois]':'titles,publicationYear,publisher,doi,relatedIdentifiers'}
        d,b=get('https://api.datacite.org/dois',opt,32)
        result=[]
        if d.get('status')==429:raise RuntimeError('rate limited')
        if d.get('status')==200:
            vals=json.loads(b)
            d['total']=vals['meta']['total']
            for z in vals['data']:
                x=z['attributes']
                result.append(dict(doi=z['id'],title=x['titles'][0]['title'][:480],year=x['publicationYear'],publisher=x['publisher'],
                    related=[f['relatedIdentifier']for f in x.get('relatedIdentifiers',[])if f.get('relatedIdentifierType') in ('DOI','bibcode')]))
        with dest.open('a')as f:f.write(json.dumps(dict(d,query=term,records=result),sort_keys=True)+'\n')
        print(i,d.get('status',d.get('error')),d.get('total'),len(result),flush=True)
        time.sleep(1.4)
def summary():
    out={}
    for m in map(json.loads,(XM/'cite.jsonl').read_text().splitlines()):
        for r in m['records']:
            out[r['doi']]=dict(r,related=' '.join(r['related']))
    write(XM/'cite.csv',list(out.values()))
    print(len(out),'unique titles')
if __name__=='__main__':run();summary()
