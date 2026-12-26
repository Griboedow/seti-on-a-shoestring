from pathlib import Path
import hashlib
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCRATCH = ROOT/'scratch'
FILE = SCRATCH/'sector11.fits'


def retrieve():
    SCRATCH.mkdir(exist_ok=True)
    records = pd.read_csv(ROOT.parent/'echoes/manifest.csv')
    r = records[(records.archive_tic==388857263)&(records.sector==11)].iloc[0]
    if not FILE.exists():
        response = requests.get(r.url,timeout=60)
        response.raise_for_status()
        assert hashlib.sha256(response.content).hexdigest()==r.sha256
        FILE.write_bytes(response.content)
    assert hashlib.sha256(FILE.read_bytes()).hexdigest()==r.sha256


if __name__ == '__main__':
    retrieve()
