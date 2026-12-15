"""Retrieve only the ESO products linked to the frozen Mon-1144 observations."""

import argparse
import hashlib
import time
from xml.etree import ElementTree

import pandas as pd
import requests

from schedule import ROOT, SCR

FOLDER = SCR / "giraffe"
DATALINK = "https://archive.eso.org/datalink/links?ID=ivo://eso.org/ID?"
PREFIX = "https://dataportal.eso.org/dataPortal/file/"


def request(url, path, signature=None):
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        for pause in (0.0, 15.0, 45.0):
            time.sleep(pause)
            try:
                reply = requests.get(url, timeout=(12, 60))
                reply.raise_for_status()
                if signature and not reply.content.startswith(signature):
                    raise ValueError(f"Bad response for {path.name}")
                path.write_bytes(reply.content)
                break
            except (ValueError, requests.RequestException) as exc:
                print(str(exc)[:180], flush=True)
                if pause == 45.0:
                    raise
        time.sleep(1.0)
    return path.read_bytes()


def products(archive_id):
    xml = request(
        DATALINK + archive_id, FOLDER / (archive_id.replace(":", "_") + ".xml")
    )
    root = ElementTree.fromstring(xml)
    keys = [x.get("name") for x in root.findall(".//{*}FIELD")]
    out = {}
    for row in root.findall(".//{*}TR"):
        data = dict(zip(keys, [item.text for item in row]))
        cat = data.get("eso_category")
        if cat not in ["SCIENCE.SPECTRUM", "ANCILLARY.MOSSPECTRA.SKY"]:
            continue
        url = data["access_url"]
        assert url.startswith(PREFIX)
        key = "science" if cat == "SCIENCE.SPECTRUM" else "sky"
        assert key not in out
        out[key] = url.split("/")[-1]
    assert out["science"] == archive_id
    return out


def download(archive_id):
    filename = archive_id.replace(":", "_") + ".fits"
    payload = request(PREFIX + archive_id, FOLDER / filename, b"SIMPLE")
    return hashlib.sha256(payload).hexdigest()


def manifest(metadata_only=False):
    df = pd.read_csv(ROOT / "spectral_times.csv")
    entries = []
    for row in df.itertuples():
        obs = products(row.archive_id)
        print(row.utc_day, obs, flush=True)
        if not metadata_only:
            hashes = {k + "_sha256": download(v) for k, v in obs.items()}
            obs.update(hashes)
        entries.append(obs)
    path = SCR / "eso_links.csv" if metadata_only else ROOT / "eso_products.csv"
    pd.DataFrame(entries).to_csv(path, index=False, lineterminator="\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--metadata-only", action="store_true")
    manifest(cli.parse_args().metadata_only)
