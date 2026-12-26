"""Read the pinned public CaRM and PyORBIT light curves and velocities."""
import csv
import hashlib
from pathlib import Path
from time import sleep

import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT.parent/'scratch/swarm'


def files():
    with (ROOT/'files.csv').open() as f:
        return list(csv.DictReader(f))


def get(row):
    path = SCR/Path(row['url']).name
    if path.exists():
        data = path.read_bytes()
    else:
        response = requests.get(row['url'], timeout=(20, 45))
        response.raise_for_status()
        data = response.content
        sleep(1)
    if hashlib.sha256(data).hexdigest() != row['sha256']:
        raise ValueError(f'Unexpected SHA-256 for {path.name}')
    blob = f'blob {len(data)}\0'.encode()+data
    if hashlib.sha1(blob).hexdigest() != row['git_sha']:
        raise ValueError(f'Unexpected Git blob ID for {path.name}')
    if not path.exists():
        SCR.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    return path


if __name__ == '__main__':
    for record in files():
        print(get(record).name, record['git_sha'])
