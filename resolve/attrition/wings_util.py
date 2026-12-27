"""AllWISE positions and propagated target, in the exposure coordinate system."""
import sys
import numpy as np
import pandas as pd
from fetch import PROJECT
sys.dont_write_bytecode = True
sys.path.insert(0,str(PROJECT/"wings"))
from shared import apparent


def coordinates(frames):
    field = pd.read_csv(PROJECT/"floor/controls.csv").set_index("star")
    world = field[["ra","dec"]].reindex(frames.star).to_numpy(copy=True)
    target = frames.star==0
    world[target] = np.array([apparent(t) for t in frames.loc[target,"mjd"]])
    assert np.isfinite(world).all()
    return world
