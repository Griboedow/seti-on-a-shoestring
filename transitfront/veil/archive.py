"""Verify the analysis tables and public paper figure before reading them."""
import csv
import hashlib
from pathlib import Path
from time import sleep

import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT.parent/'scratch/cover'
FMT = '%.10g'


def files():
    with (ROOT/'files.csv').open() as f:
        return {Path(row['url']).name: row for row in csv.DictReader(f)}


def checked(name):
    row = files()[name]
    path = SCR/name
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
    for file in files():
        print(checked(file).name)
