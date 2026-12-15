"""Estimate how much incident continuum would have to be removed in the dip interpretation."""
from pathlib import Path
import numpy as np
import pandas as pd
import requests,io

ROOT=Path(__file__).resolve().parent
SCR=ROOT/"scratch"
SITE="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
PARAMS={"-source":"J/ApJS/255/30/comp","-c":"344.4143 -29.6231","-c.rm":"12",
        "-out.max":"1000","-out.add":"_r","-out.all":"1"}
SEFD_JY=34.
DIAMETER_MAS=2.223
TEFF=8590.

def field():
    path=SCR/"vlass.tsv"
    if not path.exists():
        r=requests.get(SITE,params=PARAMS,timeout=60)
        r.raise_for_status()
        path.write_bytes(r.content)
    text=path.read_text(encoding="utf-8")
    data=pd.read_csv(io.StringIO("\n".join(x for x in text.splitlines() if x and x[0]!="#")),
                     sep="\t",skiprows=[1,2])
    return data[["_r","CompName","RAJ2000","DEJ2000","Ftot","e_Ftot","Fpeak","e_Fpeak",
                 "DupFlag","QualFlag","MainSample"]].sort_values("_r")

def main():
    df=field()
    df.to_csv(ROOT/"vlass.csv",index=False,lineterminator="\n")
    print("All entries within 12 arcmin",len(df),df.Ftot.sum(),"mJy unweighted")
    print("Main sample",df.loc[df.MainSample==1,"Ftot"].sum(),"mJy")
    # Rayleigh-Jeans disk with the apparent photospheric size and temperature.
    area=np.pi*(np.deg2rad(DIAMETER_MAS/3600000.)/2)**2
    table=pd.read_csv(ROOT/"raw_measurements.csv")
    samples=table[(table["sample"]=="original")&(table.source=="HIP113368_S")]
    output=[]
    for (band,frame),g in samples.groupby(["band","frame"]):
        freq=g.chord_hz.mean()
        model=2*1.380649e-23*TEFF*(freq/299792458.)**2*area*1.e26
        depth=-g.fractional.mean()
        output.append(dict(band=band,frame=frame,mid_hz=freq,raw_fraction=depth,
                 apparent_removed_mJy=depth*SEFD_JY*1e3,photosphere_microJy=1.e6*model,
                 ratio_to_photosphere=depth*SEFD_JY/model))
    out=pd.DataFrame(output)
    print(out.round(5).to_string(index=False))
    out.to_csv(ROOT/"continuum.csv",index=False,lineterminator="\n")
if __name__=="__main__":main()
