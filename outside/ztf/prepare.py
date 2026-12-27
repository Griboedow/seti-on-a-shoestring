"""Condense archive files for the offline timing and control checks."""
from coverage import exposures,ROOT,SCR,POS,pd,np


def prepare():
    a,b = (exposures(label) for label in POS)
    assert a.filefracday.equals(b.filefracday)
    a.to_csv(ROOT/"images.csv",index=False,float_format="%.9f")
    keep = "filefracday oid mjd ra dec catflags chi mag magerr".split()
    light = []
    for label in POS:
        d = pd.read_csv(SCR/f"{label}.csv")
        shared = d.merge(a,on="filefracday")
        assert len(shared)==len(d) and (shared.filtercode_x==shared.filtercode_y).all()
        delta = (shared.mjd_y-shared.mjd_x)*86400
        # Contrary to the general supplement, these light-curve MJDs equal OBSJD-2400000.5.
        assert np.max(np.abs(delta-shared.exptime_x/2))<.01
        light.append(d[keep].assign(object=label))
    pd.concat(light).sort_values(["filefracday","object","oid"]).to_csv(
        ROOT/"measurements.csv",index=False,float_format="%.9f")


if __name__=="__main__":
    prepare()
