import json
from datetime import datetime, timezone

import requests

from retrieve import cache


def get_mpc(name):
    keep = cache / (name.replace(" ", "") + "_ades.json")
    if keep.exists():
        return json.loads(keep.read_text())
    url = "https://data.minorplanetcenter.net/api/get-obs"
    body = {"desigs": [name], "output_format": ["ADES_DF"]}
    r = requests.get(url, json=body, timeout=100)
    r.raise_for_status()
    rows = [
        {k: v for k, v in x.items() if v is not None}
        for x in r.json()[0]["ADES_DF"]
        if x["stn"] == "T12" and x["obstime"].startswith("2020-03-24")
    ]
    assert len(rows) == 2
    keep.write_text(json.dumps(rows, ensure_ascii=False, indent=2), encoding="utf-8")
    with (cache / "queries.tsv").open("a", encoding="utf-8") as log:
        print(
            keep.name,
            datetime.now(timezone.utc).isoformat(),
            url + " GET " + json.dumps(body),
            sep="\t",
            file=log,
        )
    return rows


if __name__ == "__main__":
    for name in ("2013 XY20", "2020 CF2"):
        print(get_mpc(name))
