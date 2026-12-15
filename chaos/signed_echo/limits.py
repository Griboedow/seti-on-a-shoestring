"""Order-of-magnitude illumination and drift requirements, independent of detections."""
import numpy as np
import pandas as pd
from scipy.constants import c, astronomical_unit as au
from scipy.optimize import brentq
from data import BLOCKS, LENGTH, DT, save

T = BLOCKS*LENGTH*DT
WAVELENGTH = c/(1665.4e6)


def aperture():
    rows = []
    for r_au in (1, 100, 10000):
        r = r_au*au
        for amplitude in (.05, .10, .20, .40):
            area = amplitude*WAVELENGTH*r
            diameter = 2*np.sqrt(area/np.pi)
            rows.append(dict(radius_au=r_au, amplitude=amplitude, area_km2=area/1e6,
                             diameter_km=diameter/1e3, far_field_ratio=2*diameter**2/(WAVELENGTH*r),
                             ideal_passive_100m=np.pi*50**2/(WAVELENGTH*r)))
    return pd.DataFrame(rows)


def drift():
    rows = []
    for retention in (.90, .50, .0):
        root = brentq(lambda z: np.sinc(z)-retention, 0, 1) if retention else 1.
        df = root/(2*T)
        rows.append(dict(retention=retention, span_s=T, differential_hz=df,
                         path_rate_m_s=WAVELENGTH*df, path_change_m=WAVELENGTH*df*T))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    for key, df in (("aperture", aperture()), ("drift", drift())):
        print(df.to_string(index=False))
        save(key+".csv", df)
