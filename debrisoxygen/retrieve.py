"""Retrieve only the frozen input tables used in this test."""
import csv
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

CACHE = Path("scratch")
SOURCE = ("https://raw.githubusercontent.com/andrewmbuchan4/PyllutedWD_Public/"
          "9738ca37ca83710c9aca4b943701373686e07033/data/")


def retrieve():
    CACHE.mkdir(exist_ok=True)
    for row in csv.DictReader(open("sources.csv")):
        file = CACHE / row["name"]
        data = file.read_bytes() if file.exists() else urlopen(SOURCE + row["name"], timeout=45).read()
        if sha256(data).hexdigest() != row["sha256"]:
            raise ValueError(f"{file} differs from the frozen source")
        if not file.exists():
            file.write_bytes(data)


if __name__ == "__main__":
    retrieve()
