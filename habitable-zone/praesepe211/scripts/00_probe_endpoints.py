"""Probe public archival metadata endpoints (capabilities/availability) to find reachable URLs."""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import rate_limited_request, save_json, get_total_bytes

ENDPOINTS = {
    "vizier_asu_cds": "https://vizier.cds.unistra.fr/viz-bin/asu-tsv?-source=I/355/gaiadr3&-out=Source,RAJ2000,DEJ2000&-c=130.146417+18.796944&-c.rs=5&-out.max=5",
    "vizier_tap_cds_http": "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/capabilities",
    "vizier_asu_cfa": "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/355/gaiadr3&-out=Source,RAJ2000,DEJ2000&-c=130.146417+18.796944&-c.rs=5&-out.max=5",
    "simbad_tap_cds": "https://simbad.cds.unistra.fr/simbad/sim-tap/sync?request=doQuery&lang=adql&format=json&query=SELECT%20TOP%201%20main_id%20FROM%20basic",
    "simbad_tap_new": "https://simbad.cds.unistra.fr/simbad/sim-tap/capabilities",
    "simbad_sesame": "https://cdsweb.u-strasbg.fr/cgi-bin/nph-sesame/-oxp/NSV?2MASS+J08403514%2B1847490",
    "irsa_tap": "https://irsa.ipac.caltech.edu/TAP/capabilities",
    "exoplanetarchive_tap": "https://exoplanetarchive.ipac.caltech.edu/TAP/capabilities",
    "cadc_tap": "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/capabilities",
    "noirlab_tap": "https://datalab.noirlab.edu/tap/capabilities",
    "noirlab_astroarchive": "https://astroarchive.noirlab.edu/api/advsearch/find/?limit=1",
    "eso_tap": "https://archive.eso.org/tap_obs/capabilities",
    "gemini_archive": "https://archive.gemini.edu/jsonsummary/present/ra=130.146417/dec=18.796944/sr=0.05",
    "smoka_subaru": "https://smoka.nao.ac.jp/status/status.jsp",
    "sdss_skyserver": "https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch?cmd=SELECT+TOP+1+objid+FROM+PhotoObj&format=json",
    "cerit_wasp": "https://wasp.cerit-sc.cz/search?ra=130.146417&dec=18.796944&radius=0.01&radiusUnit=deg&limit=5",
    "hatnet_lc_index": "https://hatnet.org/",
    "mearth_index": "https://lweb.cfa.harvard.edu/MEarth/",
    "crts_index": "http://nesssi.cacr.caltech.edu/DataRelease/",
    "atlas_index": "https://fallingstar-data.com/forcedphot/",
    "wsa_ukirt": "http://wsa.roe.ac.uk/",
    "ing_casu": "http://casu.ast.cam.ac.uk/casuadc/ingarch/query",
}

def main():
    out = {}
    for name, url in ENDPOINTS.items():
        try:
            r = rate_limited_request("GET", url, timeout=12)
            out[name] = {
                "url": url,
                "final_url": r.url,
                "status": r.status_code,
                "bytes": len(r.content),
                "preview": r.text[:250].replace("\n", " "),
            }
            print(f"[OK {r.status_code}] {name}: {len(r.content)}B -> {r.url}")
        except Exception as e:
            out[name] = {"url": url, "error": str(e)}
            print(f"[ERR] {name}: {e}")
    out_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "00_endpoint_probe.json")
    save_json(out_path, {"endpoints": out, "total_bytes": get_total_bytes()})
    print("Total bytes:", get_total_bytes())

if __name__ == "__main__":
    main()
