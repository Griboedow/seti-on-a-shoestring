"""Build a unified K2-18 b spectrum table from three public deposits."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import struct
import zipfile
import zlib

import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

CACHE = Path("cache")
CACHE.mkdir(exist_ok=True)
ZENODO = ("https://zenodo.org/api/records/15685551/files/"
          "Zenodo_transmission-spectrum-and-retrievals_Luque2025.zip/content")
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/170/257/{}&-out.all=&-out.max=unlimited"
OSF = {"JExoRES": "w8qtb", "JexoPipe": "6pev4"}
VPL = "https://vpl.astro.washington.edu/spectra/{}.jpg"
LAB = [
    "dms33-36mu", "dms68-78mu", "dms90-150mu",
    "ch43_15-3_45microns", "ch47_2-8_2",
    "c2h632-35mu", "c2h662-76mu",
    "c2h431-34mu", "c2h467-72mu", "c2h490-120mu",
]
session = requests.Session()
session.mount("https://", HTTPAdapter(max_retries=Retry(
    total=3, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504])))


def sha(data):
    return hashlib.sha256(data).hexdigest()


def acquire(path, url, tail=None):
    target = CACHE / path
    if not target.exists():
        headers = {"Range": f"bytes=-{tail}"} if tail else {}
        with session.get(url, headers=headers, timeout=60, stream=True) as response:
            response.raise_for_status()
            if tail and (response.status_code != 206 or
                         response.headers.get("Content-Range") !=
                         "bytes 2923883800-2924263799/2924263800"):
                raise RuntimeError("Archive changed or HTTP Range unavailable")
            target.write_bytes(response.content)
    data = target.read_bytes()
    # An ASU response includes the query time and server instance. Only hash
    # table data for those products so the snapshot can be independently checked.
    if url.startswith(VIZIER.split("?")[0]):
        data = b"\n".join(x.rstrip() for x in data.splitlines() if x.strip() and not x.startswith(b"#"))
    return data, dict(name=path, url=url, suffix_bytes=tail, bytes=len(data), sha256=sha(data))


def frame(team, pipeline, detector, wave, width, depth, error):
    return pd.DataFrame(dict(team=team, pipeline=pipeline, detector=detector,
                             wave_um=wave, half_width_um=width, depth_ppm=depth, error_ppm=error))


def hu_visits(manifest):
    data, info = acquire("hu.zip", "https://osf.io/download/j6p7r/")
    manifest.append(info)
    spectra = []
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        for name in sorted(archive.namelist()):
            if not name.startswith("spectra/nirspec_") or "by_visit/" not in name:
                continue
            raw = archive.read(name)
            detector = re.search("nrs[12]", name.lower()).group().upper()
            grating = re.search("g[23][39]5", name.lower()).group().upper()
            visit = int(name.split(".")[-2][-1])
            if name.endswith(".spec"):
                d = pd.read_csv(io.BytesIO(raw), comment="#")
                d = d.loc[d["ignore"] == 0]
                obs = frame("Hu", "exoTEDRF", detector, d.wave, (d.waveMax-d.waveMin)/2,
                            d.yval, (d.yerrLow+d.yerrUpp)/2)
            else:
                d = pd.read_csv(io.BytesIO(raw), comment="#", sep=r"\s+")
                obs = frame("Hu", "Eureka", detector, d.wavelength, d.bin_width,
                            d["rp^2_value"]*1e6, (d["rp^2_errorneg"]+d["rp^2_errorpos"])*5e5)
            obs["grating"] = grating
            obs["visit"] = ("C" if grating == "G395" else "B") + str(visit)
            spectra.append(obs)
    table = pd.concat(spectra, ignore_index=True)
    valid = np.isfinite(table.select_dtypes("number")).all(axis=1) & (table.error_ppm > 0)
    table = table[valid].sort_values(["pipeline", "visit", "detector", "wave_um"])
    assert not table.duplicated(["pipeline", "visit", "detector", "wave_um"]).any()
    return table


def baseline_member(archive, name, manifest):
    # Read a single compressed member, using offsets from the ZIP directory.
    # The in-memory directory is relative to the 380,000 byte suffix.
    entry = archive.getinfo(name)
    lo = 2924263800 - 380000 + entry.header_offset
    hi = lo + entry.compress_size + 200
    path = CACHE / Path(name).name
    if not path.exists():
        with session.get(ZENODO, headers={"Range": f"bytes={lo}-{hi}"},
                         stream=True, timeout=60) as response:
            response.raise_for_status()
            if response.status_code != 206 or response.headers.get("Content-Range") != f"bytes {lo}-{hi}/2924263800":
                raise RuntimeError("Unexpected partial response")
            packed = response.content
        assert packed[:4] == b"PK\x03\x04" and entry.compress_type == zipfile.ZIP_DEFLATED
        start = 30 + sum(struct.unpack_from("<HH", packed, 26))
        content = zlib.decompress(packed[start:start + entry.compress_size], -15)
        assert zlib.crc32(content) == entry.CRC
        path.write_bytes(content)
    content = path.read_bytes()
    assert len(content) == entry.file_size and zlib.crc32(content) == entry.CRC
    manifest.append(dict(name=name, sha256=sha(content), bytes=len(content),
                         range_start=lo, range_end=hi))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", action="store_true", help="Write a new source hash manifest")
    args = parser.parse_args()
    manifest = []
    spectra = []
    for pipeline, key in OSF.items():
        data, info = acquire(key + ".txt", f"https://osf.io/download/{key}/")
        manifest.append(info)
        x, w, y, e = np.loadtxt(io.BytesIO(data), skiprows=1).T
        spectra.append(frame("Madhusudhan", pipeline, "MIRI", x, w, y * 1e6, e * 1e6))
    for label in ["fig4", "fig5"]:
        data, info = acquire(label + ".txt", VIZIER.format(label))
        manifest.append(info)
        tab = pd.read_csv(io.BytesIO(data), sep="\t", skiprows=[1, 2])
        for key, rows in tab.groupby(tab.columns[0]):
            if label == "fig5":
                detector, pipeline = "MIRI", f"Shift{key}"
            else:
                detector, pipeline = str(key).strip(), "Stevenson"
            err = (rows.e_Depth + rows.E_Depth) * 5e5
            spectra.append(frame("Stevenson", pipeline, detector, rows.Wave, rows.Width,
                                 rows.Depth * 1e6, err))
    data, info = acquire("spectra.zip", ZENODO, 380000)
    manifest.append(info)
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        for pipeline in ["exoTEDRF", "SPARTA"]:
            baseline_member(archive, "ZENODO/retrievals/SCARLET/scarlet_model_"
                            + pipeline + "_baseline.csv", manifest)
        for name in sorted(archive.namelist()):
            if (not name.startswith("ZENODO/transmission_spectra/") or
                    "ECF" in name or not name.endswith(".csv")):
                continue
            # zipfile verifies the CRC of each decompressed member.
            raw = archive.read(name)
            manifest.append(dict(name=name, sha256=sha(raw), bytes=len(raw)))
            table = pd.read_csv(io.BytesIO(raw))
            pipeline = Path(name).name.split("_")[0]
            if "dppm_err" not in table:
                table["dppm_err"] = (table.dppm_err_neg + table.dppm_err_pos) / 2
            if "order" in table:
                table["detector"] = "O" + table.order.astype(str)
            else:
                table["detector"] = next(key for key in ["NRS1", "NRS2", "MIRI"] if key in name)
            spectra.append(frame("Luque", pipeline, table.detector, table.wavelength, table.bin_width,
                                 table.dppm, table.dppm_err))
    for graph in LAB:
        _, info = acquire(graph + ".jpg", VPL.format(graph))
        manifest.append(info)
    visits = hu_visits(manifest)
    provenance = Path("sources.json")
    if args.snapshot:
        provenance.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    elif manifest != json.loads(provenance.read_text(encoding="utf-8")):
        raise ValueError("Inputs differ from the reference files. Inspect before using --snapshot.")
    table = pd.concat(spectra, ignore_index=True).sort_values(["team", "pipeline", "detector", "wave_um"])
    assert np.isfinite(table.select_dtypes("number")).all().all()
    assert (table.error_ppm > 0).all() and (table.half_width_um > 0).all()
    assert not table.duplicated(["pipeline", "detector", "wave_um"]).any()
    table.to_csv(CACHE / "spectra.csv", index=False, float_format="%.12g")
    visits.to_csv(CACHE / "visits.csv", index=False, float_format="%.12g")
    print(table.groupby(["team", "detector"]).size().to_string())
    print(len(table), "published binned measurements, including alternative reductions")
    print(len(visits), "per-visit measurements from Hu et al., including alternative reductions")


if __name__ == "__main__":
    main()
