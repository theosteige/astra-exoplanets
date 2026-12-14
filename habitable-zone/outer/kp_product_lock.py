from kp_product import *
def run():
    ids=authorize(LISTCODE)
    f=P/'product_lock.json'
    assert not f.exists()
    base=P/'listing_lock.json'
    refs={Path(x) for x in json.loads(base.read_bytes())['files']}|{base}
    refs.update((P/'forms').glob('*.json'))
    refs.update(map(Path,'kp_route.py kp_shapes.py kp_layout.py kp_table_spec.py kp_widget.py kp_product.py kp_product_lock.py'.split()))
    jwrite(f,dict(utc=now(),koaid=ids,files={str(p):dig(p) for p in sorted(refs)},role='One-row public IceTable search results embedded in anonymous More Search Options results for these same three HD 52711 calibration KOAIDs only. No further navigation, no files, no sign-in, no packaging, no previews or science measurements.'))
    print(dig(f),len(refs),signed_ids(dig(f)))
if __name__=='__main__':run()
