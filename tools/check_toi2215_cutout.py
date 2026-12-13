"""Explain the Sector 13 TESSCut FITS byte difference without changing the data.

Compare the original SHA-256 against a fresh file with only six 80-byte
FITS checksum cards taken from the historical header. Every byte in each
data block, including unused exposures and pixels, participates in the test.
No change to the live archive or the release. Requires the main environment.
"""
import hashlib
import io
import json
from pathlib import Path
import sys
from zipfile import ZipFile
from astropy.io import fits

BASE = Path(__file__).resolve().parents[1]
D = BASE / "release/TOI-2215"
sys.path.insert(0, str(D))
from archive_http import archive_session


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def run():
    archived = json.loads((D / "inputs/pixels.json").read_text())["13"]
    raw = json.loads((BASE / "provenance/TOI-2215/sector13-checksum-cards.json").read_text())
    require(len(raw) == 6 and all(len(line) == 80 for line in raw), "expected six cards")
    url = archived["url"]
    require(url.startswith("https://mast.stsci.edu/tesscut/api/"), "unexpected endpoint")
    with archive_session() as s:
        response = s.get(url, timeout=(20, 300))
        response.raise_for_status()
    with ZipFile(io.BytesIO(response.content)) as z:
        item, = z.infolist()
        require(item.file_size == archived["size"], "different length")
        current = z.read(item)
    print("Live cutout bytes", len(current), "SHA-256", digest(current))
    print("Historical cutout SHA-256", archived["archive_sha256"])
    test = bytearray(current)
    with fits.open(io.BytesIO(current), memmap=False) as hdus:
        require(len(hdus) == 3, "expected three HDUs")
        for i, hdu in enumerate(hdus):
            require(hdu.verify_checksum() == 1 and hdu.verify_datasum() == 1, "live FITS checksum")
            print(f"HDU {i} DATASUM {hdu.header['DATASUM']}   {hdu.header.comments['CHECKSUM']}")
            for j, key in enumerate(("CHECKSUM", "DATASUM")):
                old = fits.Card.fromstring(raw[2*i+j])
                require(old.keyword == key and hdu.header.count(key) == 1, "keyword")
                if key == "DATASUM":
                    require(str(old.value).strip() == str(hdu.header[key]).strip(), "changed DATASUM")
                pos = hdu.fileinfo()["hdrLoc"] + 80*hdu.header.index(key)
                require(current[pos:pos+8].decode("ascii").strip() == key, "offset")
                test[pos:pos+80] = raw[2*i+j].encode("ascii")
    print("SHA-256 using original checksum cards", digest(test))
    require(digest(test) == archived["archive_sha256"], "differences beyond checksum cards")
    print("All non-checksum bytes match the original FITS, including the entire data payload.")


if __name__ == "__main__":
    run()
