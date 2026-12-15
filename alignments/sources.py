"""Retrieve the public TRAPPIST-1 dynamical solution and K2 short-cadence product."""
from pathlib import Path
import argparse
import hashlib
import json

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

CACHE = Path("cache")
CACHE.mkdir(exist_ok=True)
VERSION = "0a417ab77425a016eed2b492efa8a556631ac152"
DYNAMIC = "https://raw.githubusercontent.com/ericagol/TRAPPIST1_Spitzer/" + VERSION + "/data/"
K2 = ("https://stpubdata.s3.amazonaws.com/k2/public/lightcurves/"
      "c12/200100000/64000/ktwo200164267-c12_slc.fits")
PIXELS = ("https://stpubdata.s3.amazonaws.com/k2/public/target_pixel_files/"
          "c12/200100000/64000/ktwo200164267-c12_spd-targ.fits.gz")
FILES = {"k2sc.fits": K2,
         "target.fits.gz": PIXELS,
         "elements_noprior_students.txt": DYNAMIC + "elements_noprior_students.txt",
         "times_obs_and_posterior.txt": DYNAMIC + "times_obs_and_posterior.txt",
         "data_T1_photdyn_chain_noprior_short.txt": DYNAMIC + "T1_photdyn_chain_noprior_short.txt"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", action="store_true")
    parser.add_argument("--core", action="store_true", help="Skip the large target pixel product")
    args = parser.parse_args()
    session = requests.Session()
    session.mount("https://", HTTPAdapter(max_retries=Retry(
        total=3, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504])))
    info = []
    for name, url in FILES.items():
        if args.core and name == "target.fits.gz":
            continue
        path = CACHE / name
        if not path.exists():
            tmp = path.with_suffix(".partial")
            with session.get(url, timeout=120, stream=True) as r:
                r.raise_for_status()
                with tmp.open("wb") as target:
                    for chunk in r.iter_content(2**20):
                        target.write(chunk)
            tmp.replace(path)
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        info.append(dict(name=name, url=url, bytes=path.stat().st_size, sha256=digest))
    manifest = Path("sources.json")
    if args.snapshot:
        assert not args.core
        manifest.write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    else:
        expected = json.loads(manifest.read_text(encoding="utf-8"))
        if args.core:
            expected = [r for r in expected if r["name"] != "target.fits.gz"]
        if info != expected:
            raise ValueError("Source checksum differs from the reference run")
    print("Verified", len(info), "public source files,", sum(o["bytes"] for o in info), "bytes")


if __name__ == "__main__":
    main()
