"""Read the independent STScI BT-Settl spectra for the long-wave test."""

import numpy as np
import pandas as pd
from astropy.io import fits

from observe import save
from retrieve import SCR, WISE, get

GRID = "https://ssb.stsci.edu/trds/grid/phoenix/phoenixm00/"
TEMPS = (2400, 2600, 2800, 3000, 3200, 3300, 3400, 3500, 3600, 3700, 3800)


def main():
    rows = [
        get(
            "RSR-W3.txt",
            WISE.replace("W2", "W3"),
            shared=["photosphere/scratch/RSR-W3.txt", "infrared/data/RSR-W3.txt"],
            signature=b"#",
        )
    ]
    out = []
    for temp in TEMPS:
        name = f"phoenixm00_{temp}.fits"
        rows.append(
            get(
                name,
                GRID + name,
                shared=["photosphere/scratch/" + name],
                signature=b"SIMPLE",
            )
        )
        with fits.open(SCR / name, memmap=False) as ff:
            assert float(ff[0].header["TEFF"]) == temp and "BT-Settl" in str(
                ff[0].header
            )
            d = ff[1].data
            wave = d["WAVELENGTH"].astype(float) / 10000.0
            assert wave[-1] > 28 and np.all(np.diff(wave) > 0)
            for column in ("g45", "g50", "g55"):
                entry = {"temp": temp, "logg": float(column[1:]) / 10}
                flux = d[column].astype(float)
                for band in ("W2", "W3"):
                    x, r = np.loadtxt(SCR / f"RSR-{band}.txt", usecols=(0, 1)).T

                    def photons(D, w=wave, p=flux, j=x, y=r):
                        return D**3 * np.trapezoid(
                            p * w * np.interp(w / D, j, y, left=0, right=0), w
                        )

                    e = 0.00042
                    entry[band] = photons(1.0)
                    assert entry[band] > 0
                    entry["beam_" + band] = (photons(1.0 + e) - photons(1.0 - e)) / (
                        2 * e * entry[band]
                    )
                out.append(entry)
    save(pd.DataFrame(rows), "ir_models.csv")
    df = pd.DataFrame(out)
    for band in ["W2", "W3"]:
        df["relative_" + band] = df[band] / df.logg.map(
            df[df.temp == 3200].set_index("logg")[band]
        )
    print(df.query("logg==5").round(5).to_string(index=False))
    save(df, "ir_atmospheres.csv")


if __name__ == "__main__":
    main()
