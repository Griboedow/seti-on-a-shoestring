"""Additional K2 and Kepler planet controls fixed after the first comparison."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import time
import sys
import requests

from study import HERE, ROOT, CACHE, inputs, verify, fits, np, pd, analyze, load, shifted

BASE = "https://stpubdata.s3.amazonaws.com/"
STAMPS = ["2010174085026", "2010265121752", "2010355172524", "2011073133259"]


def cases():
    catalog = pd.read_csv(ROOT / "halo_control/archive.csv").set_index("pl_name")
    for name in ["HD 3167 b", "K2-232 b", "WASP-85 A b"]:
        p = catalog.loc[name]
        epic = p.epic_hostname.split()[-1]
        q = int(p.k2_campaigns)
        base = f"k2/public/target_pixel_files/c{q}/{epic[:4]}00000/{epic[4:6]}000/"
        yield name, f"c{q:02}", p, BASE+base+f"ktwo{epic}-c{q:02}_lpd-targ.fits.gz"
    tab = pd.read_csv(HERE / "kepler.csv")
    kept = tab[tab.kepler_name.notna() & ~tab.kepid.duplicated(keep=False) & (tab.koi_depth >= 60)]
    assert len(kept) == 5
    for r in kept.itertuples():
        p = pd.Series(dict(pl_orbper=r.koi_period, pl_trandur=r.koi_duration,
                           pl_trandep=r.koi_depth*1e-4, pl_tranmid=r.koi_time0bk+2454833))
        kic = f"{r.kepid:09}"
        for q, stamp in enumerate(STAMPS, 5):
            url = BASE+f"kepler/public/target_pixel_files/{kic[:4]}/{kic}/kplr{kic}-{stamp}_lpd-targ.fits.gz"
            yield r.kepler_name, f"q{q:02}", p, url


def path(url):
    return CACHE / url.split("/")[-1]


def fetch_one(case):
    name, campaign, _, url = case
    p = path(url)
    for i in range(3):
        try:
            if not p.exists():
                response = requests.get(url, timeout=(15, 80))
                response.raise_for_status()
                tmp = p.with_suffix(".part")
                tmp.write_bytes(response.content)
                assert tmp.read_bytes()[:2] == b"\x1f\x8b"
                tmp.replace(p)
            h = fits.getheader(p)
            assert int(h["KEPLERID"]) == int(p.name[4:13])
            if campaign.startswith("q"):
                assert h["QUARTER"] == int(campaign[1:])
            sha = hashlib.sha256(p.read_bytes()).hexdigest()
            print(name, campaign, p.stat().st_size, flush=True)
            return dict(name=name, campaign=campaign, url=url, sha256=sha)
        except (requests.RequestException, OSError, EOFError) as err:
            print(name, campaign, err, flush=True)
            time.sleep(2**i)
    return dict(name=name, campaign=campaign, url=url, sha256="unavailable")


def fetch():
    CACHE.mkdir(exist_ok=True)
    record = HERE / "extra_inputs.csv"
    if record.exists():
        saved = pd.read_csv(record)
        expected = saved[saved.sha256 != "unavailable"].reset_index(drop=True)
        allowed = set(expected.url)
        jobs = [case for case in cases() if case[-1] in allowed]
    else:
        expected = None
        jobs = list(cases())
    with ThreadPoolExecutor(2) as pool:
        frame = pd.DataFrame(pool.map(fetch_one, jobs))
    if expected is not None:
        pd.testing.assert_frame_equal(expected, frame)
    else:
        frame.to_csv(record, index=False)


def replay(file, planet, template, amplitude):
    # Reuse the control mask and the out-of-transit row definitions. The
    # translated HD 139139 train starts at cadence zero and never wraps here.
    h, ii, x, y, ratio, _, _ = load(file, planet, None)
    h[:] = 0
    n = min(len(h), len(template))
    h[:n] = template[:n]
    q, scores, _, ok, norm = shifted(x, ii, h, y[:, :2])
    ix = np.linspace(1, len(ok)-1, 256).astype(int)
    g = h[(ii[:, None]-ok[ix]) % len(h)]
    w = g - q @ (q.T @ g)
    direct, base = scores.T
    sa = direct[ix] + amplitude*norm[ix]
    sb = base[ix] + amplitude*(w * g * ratio[:, None]).sum(axis=0)/norm[ix]
    direct_pass = (sa > 0) & ((direct[:, None] >= sa).mean(axis=0) <= .01)

    def flags(core):
        ranks = ((direct-base)[:, None] >= sa-core).mean(axis=0)
        return int((direct_pass & (core < .5*sa) & (ranks <= .01)).sum())

    return dict(hd_uniform=flags(sb), hd_outside=flags(base[ix]))


def main():
    hashes = pd.read_csv(HERE / "extra_inputs.csv").set_index("url").sha256
    target, digest, _ = next(inputs())
    verify(CACHE / target, digest)
    hd = load(CACHE / target, None, None)[0]
    amplitude = pd.read_csv(HERE / "summary.csv").iloc[0].A
    records = []
    for name, run, planet, url in cases():
        if hashes[url] == "unavailable":
            continue
        p = path(url)
        verify(p, hashes[url])
        record, _, _ = analyze(p, planet, None)
        control = replay(p, planet, hd, amplitude)
        records.append(dict(name=name, campaign=run, **record, **control))
        print(name, run, round(record["flatness"], 2), round(record["B_over_A"], 3),
              record["eligible"], record["pooled"], record["outside_hits"], control, flush=True)
    pd.DataFrame(records).to_csv(HERE / "extra_controls.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        fetch()
    else:
        main()
