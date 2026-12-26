"""Read the SPIPS3 data literals only. Never import or execute the remote file."""
from pathlib import Path
import ast
import hashlib
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT.parent/'scratch/aperture'
REV = '946416f3093c7d77f06e5e225a8884a21b6fc45b'
URL = f'https://raw.githubusercontent.com/amerand/SPIPS3/{REV}/delta_cep_data.py'
SHA = '5ce10168440a6134aafb95f824da43e1afeb1574b0e2d2470b33c3ed5ee54f42'


def read():
    path = SCR/'delta_cep_data.py'
    if path.exists():
        content = path.read_bytes()
    else:
        response = requests.get(URL, timeout=(15, 60))
        response.raise_for_status()
        content = response.content
    if hashlib.sha256(content).hexdigest() != SHA:
        raise ValueError('Data hash mismatch')
    if not path.exists():
        SCR.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
    nodes = ast.parse(content).body
    assert len(nodes) == 1 and nodes[0].targets[0].id == 'data'
    return ast.literal_eval(nodes[0].value)


if __name__ == '__main__':
    print(URL, len(read()), 'rows', SHA)
