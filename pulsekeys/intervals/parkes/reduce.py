"""Read the Parkes search-mode file and reduce the common dedispersed interval."""

import json

import numpy as np
from astropy.io import fits
from fetch import FILE, HERE, download

DM = 478.6
BIN = 16
UNPACK = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)


def reduce_file():
    with fits.open(FILE, memmap=True) as hdus:
        h = hdus[0].header
        table = hdus["SUBINT"]
        s, a = table.header, table.data
        assert h["SRC_NAME"] == "J1643-4505" and h["OBS_MODE"] == "SEARCH"
        assert (h["STT_IMJD"], h["STT_SMJD"]) == (56866, 31153)
        assert s["POL_TYPE"] == "AA+BB" and s["NPOL"] == 1
        assert (s["NBITS"], s["SIGNINT"], s["NCHAN"], s["NSBLK"]) == (2, 0, 1024, 2048)
        row_dt = s["TBIN"] * s["NSBLK"]
        np.testing.assert_allclose(a["TSUBINT"], row_dt, rtol=0, atol=1e-7)
        np.testing.assert_allclose(
            a["OFFS_SUB"], (np.arange(len(a)) + 0.5) * row_dt, rtol=0, atol=1e-6
        )
        freq = a["DAT_FREQ"][0].astype(float)
        assert np.allclose(a["DAT_FREQ"], freq, rtol=0, atol=1e-6)
        channels = (freq >= 1185) & (freq <= 1519)
        dt = BIN * s["TBIN"]
        freq = freq[channels]
        delay = np.rint(4148.808 * DM * (freq**-2 - freq.max() ** -2) / dt).astype(int)
        longest = int(delay.max())
        per = s["NSBLK"] // BIN
        n = len(a) * per
        total, mass = np.zeros(n + longest), np.zeros(n + longest)
        valid = 0
        for start in range(0, len(a), 16):
            batch = a[start : start + 16]
            packed = batch["DATA"].reshape(len(batch), -1)
            raw = UNPACK[packed].reshape(len(batch), per, BIN, 1024)
            x = (
                raw.sum(axis=2, dtype=np.uint16)[:, :, channels].astype(np.float32)
                / BIN
            )
            w = batch["DAT_WTS"][:, channels].astype(float)
            noise = x.std(axis=1)
            w[(noise < 0.05) | (noise > 0.5)] = 0
            assert np.isfinite(w).all() and (w >= 0).all()
            valid += np.count_nonzero(w)
            scale, offset = (batch[key][:, channels] for key in ("DAT_SCL", "DAT_OFFS"))
            x = (x - s["ZERO_OFF"]) * scale[:, None, :] + offset[:, None, :]
            # Each channel's DC level is estimated on approximately two seconds.
            baseline = (x.mean(axis=1) * w).sum(axis=0) / np.maximum(
                w.sum(axis=0), 1e-15
            )
            y = (x - baseline) * w[:, None, :]
            indices = np.arange(len(batch) * per)[:, None] + (longest - delay)
            target = slice(start * per, (start + len(batch)) * per + longest)
            total[target] += np.bincount(
                indices.ravel(), weights=y.ravel(), minlength=len(indices) + longest
            )
            mass[target] += np.bincount(
                indices.ravel(),
                weights=np.broadcast_to(w[:, None, :], y.shape).ravel(),
                minlength=len(indices) + longest,
            )
        assert (mass[longest:n] > 0).all()
        series = total[longest:n] / mass[longest:n]
        series -= np.median(series)
        rms = 1.4826 * np.median(abs(series))
        clipped = np.count_nonzero(abs(series) > 6 * rms)
        y = np.clip(series / rms, -6, 6).astype(np.float32)
        assert np.isfinite(y).all()
        np.savez_compressed(HERE / "intensity.npz", y=y, dt=dt)
        meta = {
            "rows": len(a),
            "native_dt": s["TBIN"],
            "rebin": BIN,
            "dm": DM,
            "channels": len(freq),
            "min_mhz": freq.min(),
            "max_mhz": freq.max(),
            "accepted_channel_rows": int(valid),
            "all_channel_rows": len(freq) * len(a),
            "max_delay_bins": longest,
            "samples": len(y),
            "seconds": dt * len(y),
            "clipped_samples": int(clipped),
            "min_weight": float(mass[longest:n].min()),
            "max_weight": float(mass[longest:n].max()),
        }
        (HERE / "reduction.json").write_text(
            json.dumps(meta, indent=2) + "\n", encoding="utf-8"
        )
        print(meta)


if __name__ == "__main__":
    download()
    reduce_file()
