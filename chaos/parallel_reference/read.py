"""Stream only ZIP-member prefixes. Read number buffers as data, never unpickle."""
from hashlib import sha256
import csv
import io
import pickletools
from pathlib import Path
import struct
import time
import zipfile
import zlib
import numpy as np

HERE = Path(__file__).resolve().parent
SCR = HERE/'scratch'
URL = 'https://zenodo.org/records/7901384/files/B1937GPs.zip'
TOTAL = 45886898265
TAIL = 8192
CHUNK = 12500000
DT = .32
N = 12500
PILOT = (58245, 327)


def table(file, rows):
    with (HERE/file).open('w', newline='', encoding='utf8') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def records(file):
    with (HERE/file).open(encoding='utf8') as f:
        return list(csv.DictReader(f))


def get(start, size, offline=False):
    end = start+size-1
    dest = SCR/f'{start}_{size}.bin'
    if not dest.exists() and not offline:
        SCR.mkdir(exist_ok=True)
        import requests
        for i in range(4):
            try:
                head = {'Range':f'bytes={start}-{end}', 'Accept-Encoding':'identity'}
                with requests.get(URL, headers=head, stream=True, timeout=(10,60)) as r:
                    if r.status_code != 206 or r.headers.get('Content-Range') != f'bytes {start}-{end}/{TOTAL}':
                        raise IOError((r.status_code, r.headers.get('Content-Range')))
                    raw = r.content
                    if len(raw) != size:
                        raise IOError('short range')
                    dest.write_bytes(raw)
                    break
            except OSError:
                if i == 3:
                    raise
                time.sleep(2**i)
    raw = dest.read_bytes()
    assert len(raw) == size
    return dict(start=start, bytes=size, sha256=sha256(raw).hexdigest()), raw


class Directory(io.BytesIO):
    def tell(self):
        return super().tell()+TOTAL-TAIL

    def seek(self, offset, whence=0):
        if whence == 0:
            offset -= TOTAL-TAIL
        super().seek(offset, whence)
        return self.tell()


def archive(offline=False):
    info, raw = get(TOTAL-TAIL, TAIL, offline)
    with zipfile.ZipFile(Directory(raw)) as f:
        return info, {item.filename:item for item in f.infolist()}


def load(epoch, freq, chunks, count, offline=False):
    _, members = archive(offline)
    name = f'B1937GPs/B1937GPs_{epoch}_{freq:.4f}.pb'
    entry = members[name]
    assert entry.compress_type == zipfile.ZIP_DEFLATED and chunks*CHUNK < entry.compress_size
    rows = []
    tail = zlib.decompressobj(-15)
    p = bytearray()
    for i in range(chunks):
        row, compressed = get(entry.header_offset+i*CHUNK, CHUNK, offline)
        rows.append(dict(member=name, **row))
        if i == 0:
            assert compressed[:4] == b'PK\x03\x04'
            a,b = struct.unpack_from('<HH', compressed, 26)
            assert compressed[30:30+a].decode() == name
            compressed = compressed[30+a+b:]
        p.extend(tail.decompress(compressed))
    t = []
    values = []
    metadata = []
    fields = []
    for op, value, offset in pickletools.genops(p):
        if op.name == 'BINBYTES' and len(value) == N*16:
            if len(values) == count:
                break
            values.append(np.frombuffer(value, '<c8').reshape(N, 2).T)
        if op.name == 'BYTEARRAY8' and len(value) == 8:
            t.append(struct.unpack('<d',value)[0])
        if op.name == 'SHORT_BINBYTES' and len(value) == 8:
            metadata.append(struct.unpack('<d',value)[0])
        if op.name == 'SHORT_BINUNICODE':
            fields.append(value)
    assert all(k in fields for k in ('DualPolarizationSignal', 'c8', '<', 'circular', 'utc', 'MHz', '_jd1', '_jd2'))
    assert len(values) == count and len(t) == 2*count
    assert set(metadata) == {3.125, float(freq)} and metadata.count(float(freq)) == count
    jd1, jd2 = np.array(t).reshape(-1, 2).T
    utc = ((jd1-2400000.5-epoch)+jd2)*86400
    assert np.all((utc >= 0) & (utc < 86400))
    x = np.asarray(values)
    assert np.isfinite(x).all()
    return rows, utc, x
