from kp_cal import *
def run():
    k=identify()
    f=P/'calibration_lock.json';assert not f.exists()
    base=P/'product_lock.json'
    files={Path(v)for v in json.loads(base.read_bytes())['files']}|{base,Path('kp_cal.py'),Path('kp_cal_lock.py')}
    files.update((P/'products').glob('*.json'))
    jwrite(f,dict(utc=now(),koaid=k,files={str(p):dig(p)for p in sorted(files)},role='Only HD 52711 isolated calibration exposure, publicly linked Lev2 listing and up to one exact KP.20251229.43257.20_L2.fits or .fits.gz via explicit same-archive public hyperlink, 32 MiB bounded memory. Record schema and hashes. No credentials, no forms requesting file packages, no email, no guessed file route, no spectra, plots, science sample or other exposures. Calibration is retrospective and cannot test any signal.'))
    print(dig(f),len(files),check(dig(f)))
if __name__=='__main__':run()
