"""Fetch the two K2 C15 products and record exact file hashes."""
from pathlib import Path
import hashlib
import requests
import time

ROOT = Path(__file__).resolve().parent
SCR = ROOT/'scratch'
SCR.mkdir(exist_ok=True)
URLS = {
    'target': 'https://stpubdata.s3.amazonaws.com/k2/public/target_pixel_files/c15/249700000/06000/ktwo249706694-c15_lpd-targ.fits.gz',
    'collateral': 'https://archive.stsci.edu/missions/k2/kll/ktwo132-c15_coll.fits.gz',
}
paths = {k: SCR/url.split('/')[-1] for k, url in URLS.items()}

def main():
    out = []
    for key, url in URLS.items():
        path = paths[key]
        if not path.exists():
            for trial in range(4):
                try:
                    with requests.get(url, stream=True, timeout=(20, 100)) as response:
                        response.raise_for_status()
                        partial = path.with_suffix('.part')
                        with partial.open('wb') as f:
                            for chunk in response.iter_content(2**19):
                                f.write(chunk)
                        if 'Content-Length' in response.headers:
                            assert partial.stat().st_size == int(response.headers['Content-Length'])
                        partial.replace(path)
                        break
                except (requests.RequestException, AssertionError):
                    if trial == 3:
                        raise
                    time.sleep(5 + 15*trial)
        with path.open('rb') as f:
            sha = hashlib.file_digest(f, 'sha256').hexdigest()
        print(key, path.stat().st_size, sha)
        out.append(f'{sha}  {path.name}')
    (ROOT/'inputs.sha256').write_text('\n'.join(out)+'\n')

if __name__ == '__main__':
    main()
