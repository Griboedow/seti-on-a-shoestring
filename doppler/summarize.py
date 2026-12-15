"""Verify the frozen HARPS predictions and recompute like-for-like checks across all 80 lines."""
import hashlib,json,sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from reproducibility.frozen_inputs import manifest_digest

def verify(path,expected):
    # The original experiment recorded raw Windows file digests. Account for
    # Git newline normalization when auditing a checkout on another platform.
    data=path.read_bytes()
    lf=data.replace(b"\r\n",b"\n")
    for s in (data,lf,lf.replace(b"\n",b"\r\n")):
        if manifest_digest(path,hashlib.sha256(s).hexdigest())==expected:return
    raise ValueError(f"Hash mismatch for {path.name}")

def collect(partial=False):
    results=[];calibration=[]
    for folder in ("results","refined"):
        for late in sorted((ROOT/folder).glob("*_late.csv")):
            early=late.with_name(late.name.replace("_late.","_early."))
            calibration_path=late.with_name(late.name.replace("_late.","_injections."))
            if not calibration_path.exists() and partial:continue
            for path in (early,late):
                check=json.loads(path.with_suffix(".json").read_text())
                verify(early,check.get("early_csv",check.get("early")))
                hashes=check.get("input_hashes",check.get("inputs"))
                for filename,sha in hashes.items():verify(ROOT/filename,sha)
            prior=pd.read_csv(early)
            a=pd.read_csv(late)
            assert len(a)==5 and (prior.idx==a.idx).all() and (prior["rank"]==a["rank"]).all()
            assert np.allclose(prior.air_A,a.air_A,atol=1.e-8,rtol=0.)
            model=a.model.iloc[0] if "model" in a else "circular"
            a["model"]=model
            a["early_score"]=prior.score
            a["early_nights"]=prior.nights
            a["validation"]=a[["p_wave","p_shuffle"]].max(axis=1,skipna=False).fillna(1.)
            a["family_80"]=np.minimum(1.,80*a.validation)
            a["passes"]=a.family_80<=.05
            a=a[["planet","model","rank","idx","air_A","early_nights","nights","contributors",
                 "early_score","score","p_wave","p_shuffle","n_perm","validation","family_80","passes",
                 "reverse_at_line","star_at_line","earth_at_line","positive_nights","clipped_nights"]]
            results.append(a)
            inj=pd.read_csv(calibration_path)
            inj["model"]=model
            inj["passed_80"]=inj.selected&(inj.p_wave*80<=.05)&(inj.p_shuffle*80<=.05)
            assert (inj.p_shuffle.notna()|~inj.selected|(inj.p_wave*80>.05)).all()
            assert (inj.passed_80<=inj.qualified).all()
            calibration.append(inj)
    data=pd.concat(results,ignore_index=True)
    injections=pd.concat(calibration,ignore_index=True)
    sensitivity=injections.groupby(["planet","model","amplitude"],as_index=False).agg(
        injected=("selected","size"),selected=("selected","sum"),passed_80=("passed_80","sum"))
    assert (sensitivity.injected==20).all()
    if not partial:
        assert len(data)==80 and len(injections)==2560 and data.planet.nunique()==13
        assert data.groupby(["planet","model"]).size().eq(5).all()
        data.to_csv(ROOT/"validation.csv",index=False,float_format="%.13g",lineterminator="\n")
        sensitivity.to_csv(ROOT/"sensitivity.csv",index=False,lineterminator="\n")
    print("Predictions",len(data),"passes",int(data.passes.sum()),"injected",len(injections))
    print(data.nsmallest(5,"validation")[["planet","model","air_A","score","p_wave","p_shuffle","family_80"]].round(5).to_string(index=False))
    print(sensitivity.groupby("amplitude").passed_80.sum().to_dict())
    return data,sensitivity

if __name__=="__main__":collect("--partial" in sys.argv)
