"""Descriptive phase errors after the convention audit. No added acceptance cuts."""
import numpy as np
from archive import HERE
from measure import table, rms


def errors():
    for stage in "ABCDEF":
        source = "baseline.npz" if stage in "ABC" else "repeat_baseline.npz"
        with np.load(HERE/source) as vis, np.load(HERE/(stage+".npz")) as station:
            use = np.arange(128)%4!=2
            line = station["products"][use,:,0,2].conj()
            data = vis[stage][:,0]
            assert station["valid"][use,:,0].all() and (data[...,2]>0).all()
        # In circular coordinates the off-diagonal entries of V V^H and V^H V
        # are the two phase proxies. No cross-frequency fringe alignment is needed.
        z = data[...,0].astype(float)+1j*data[...,1]
        m = z[:,:,[0,2,3,1]].reshape(96,3,2,2)
        h = m.conj().swapaxes(-1,-2)
        witness = np.stack([(m@h)[:,:,0,1].sum(axis=1),(h@m)[:,:,0,1].sum(axis=1)],axis=1)
        for i,site in enumerate(["JB","WB"]):
            adjusted = np.angle(witness[:,i]*line[:,i].conj())
            errors = np.angle(np.exp(1j*(adjusted.reshape(32,3)@[2,-3,1])))
            yield dict(stage=stage,site=site,slot_rms_deg=rms(np.rad2deg(adjusted)),
                       corrected_residual_rms_deg=rms(np.rad2deg(errors)))


if __name__=="__main__":
    table("precision.csv",list(errors()),True)
