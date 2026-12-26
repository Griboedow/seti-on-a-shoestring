"""Compare the moment displacements to the axes of the TESS image plate scale."""
import sys

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

from double import measures, estimate
from extract import PROJECT
from positions import load, fit, path


def angle(v,axis):
    return np.degrees(np.arccos(np.clip(abs(v@axis)/np.linalg.norm(v),0,1)))


def analyze(later=False):
    rng = np.random.default_rng(413811)
    clock = pd.read_csv(PROJECT/"epoch/fits.csv").query("mode=='joint' and band=='rv' and not elliptic").iloc[0]
    prefix = "later_" if later else ""
    events = pd.read_csv(prefix+"events.csv")
    cases=[]
    sectors = pd.read_csv("later_cuts.csv").sector.tolist() if later else [19,60]
    for sector in sectors:
        t,data,center,_ = load(sector)
        aperture = fits.getheader(path(sector),2)
        visit = fits.getheader(path(sector))
        matrix = WCS(aperture,naxis=2).celestial.pixel_scale_matrix * 3600.
        ev,vectors = np.linalg.eigh(matrix.T@matrix)
        axis = vectors[:,0] * np.sign(vectors[1,0])
        base = dict(sector=sector,camera=visit["CAMERA"],ccd=visit["CCD"],scale_low=np.sqrt(ev[0]),
                    scale_high=np.sqrt(ev[1]),ratio=np.sqrt(ev[1]/ev[0]),axis_col=axis[0],axis_row=axis[1])
        starts = events[events.sector==sector]
        for corrected in (True,False):
            blocks = measures(t,data,center,clock,starts.time,corrected)
            weights = rng.multinomial(len(blocks),np.ones(len(blocks))/len(blocks),size=20000)
            _,second,first = estimate(np.einsum("nb,bjk->njk",weights,blocks))
            _,d2,d1 = estimate(blocks.sum(axis=0))
            spectra = {"first":d1-d2}
            if corrected and not later:
                bright = pd.read_csv("positions.csv").query("sector==@sector")
                weak = pd.read_csv("weak.csv").query("sector==@sector and not pre")
                for tag,frame in (("strong",bright),("weak",weak)):
                    spectra[tag] = frame[["col","row"]].values.mean(axis=0) - d2
            if corrected:
                points = [fit(t,data,center,start,full=True) for start in starts[starts.main].time]
                points = [w for w in points if w is not None]
                if points:
                    spectra["pooled"] = np.average([p[1] for p in points],
                                                 weights=[p[2] for p in points],axis=0)-d2
            for key,offset in spectra.items():
                direction = matrix@offset
                row = dict(base,corrected=corrected,signal=key,blocks=len(blocks),col=offset[0],
                           row=offset[1],pixels=np.linalg.norm(offset),east=direction[0],
                           north=direction[1],degrees=angle(offset,axis))
                if key=="first":
                    r95 = np.quantile(np.linalg.norm(first-second-offset,axis=1),.95)
                    row["error95"]=r95
                    row["measurable"]=(row["ratio"]>=1.01 and len(blocks)>=6
                                       and row["pixels"]>max(.03,r95))
                cases.append(row)
    result=pd.DataFrame(cases)
    print(result[["sector","corrected","signal","pixels","east","north","degrees","error95","measurable"]])
    result.to_csv(prefix+"axes.csv",index=False,float_format="%.8g")


if __name__=="__main__":
    analyze("--followup" in sys.argv)
