"""Reproduce the original spectral image cuts on a new set of stars."""
from sample import ROOT, REPO, SCR, standards, save, np, pd, sys
import time
import json
import requests
from datetime import datetime, timezone

sys.path.insert(0, str(REPO / 'colour'))
import collect
import photometry

collect.SCR = SCR / 'd6'
collect.SCR.mkdir(exist_ok=True)


def plan(session):
    dest = ROOT / 'selection.csv'
    if dest.exists():
        return pd.read_csv(dest, dtype={'id': str})
    rows = []
    for t in standards().iloc[1:].itertuples():
        for rep in range(3):
            try:
                v = collect.select(session, t)
                break
            except Exception:
                if rep == 2:
                    raise
                time.sleep(120. * (rep + 1))
        q = v[v.det == 6].copy()
        assert 1 <= len(q) <= 18
        rows.append(q)
        print(collect.now(), 'planned', t.id, len(q), flush=True)
    out = pd.concat(rows, ignore_index=True)
    out['release'] = 'dr1'
    out['key'] = ['ph%03d' % i for i in out.index]
    assert not out.duplicated(['id', 'obs_id']).any()
    save(out, 'selection.csv')
    return out


def fit(r, t, p):
    # The common code also computes a Ks-normalized auxiliary column.
    # Supply its fiducial value and use only the directly measured mJy flux.
    t = t.copy()
    t['Ksmag'] = 8.176
    result = photometry.measure(r, t)
    result.pop('mJy', None)
    p.with_suffix('.tmp').write_text(json.dumps(result, default=lambda x: x.item()))
    p.with_suffix('.tmp').replace(p)


def run():
    s = collect.session()
    tasks = plan(s)
    if '--plan' in sys.argv:
        return
    stars = standards().set_index('id')
    dest = SCR / 'fits'
    dest.mkdir(exist_ok=True)
    consecutive = 0
    for rep in range(3):
        for r in tasks.itertuples():
            path = dest / (r.key + '.json')
            if path.exists():
                continue
            if '--campaign' in sys.argv and datetime.now(timezone.utc) >= datetime(2026, 12, 15, 23, 45, tzinfo=timezone.utc):
                return
            download = not collect.file_for(r).exists()
            try:
                t = stars.loc[r.id]
                collect.retrieve(s, r, t)
                fit(r, t, path)
                consecutive = 0
            except Exception as e:
                print(collect.now(), r.key, type(e).__name__, str(e)[:90], flush=True)
                consecutive += 1
                if consecutive >= 4:
                    raise
                status = getattr(getattr(e, 'response', None), 'status_code', 0)
                time.sleep(300. if status in (403, 429, 503) else 70.)
            if download:
                time.sleep(25.)
    for table, paths in [('manifest', [collect.file_for(r).with_suffix('.json') for r in tasks.itertuples()]),
                         ('photometry', [dest / (r.key + '.json') for r in tasks.itertuples()])]:
        frame = pd.DataFrame([json.loads(p.read_text()) for p in paths if p.exists()])
        save(frame, table + '.csv')
        print(collect.now(), table, len(frame), len(tasks), flush=True)


if __name__ == '__main__':
    run()
