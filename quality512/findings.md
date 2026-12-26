# Real structure inside impulse-flagged peaks

**A cut on zero quality would remove the brightest two-minute sample in 83 of 247 supported positive peaks.** In 60 of those 83 cases even the six short samples covering the peak had *no* flags. Both products use the same spacecraft exposures. They show strong time structure but cannot independently establish an astronomical source. No technological origin is inferred.

![The strongest slow-flagged peaks with no fast flags in the two samples and the total counts](flags.png)

## What is being lost?

The [plan](plan.md) was prompted by a [known UV flare](../fluorescence/findings.md) outside these paired visits. The flag is not an instruction to destroy the data. The fluxes remain in the archive. We tested the effect of a common user selection. Our sample is three deliberately active fields, AP Col, SCR J0740−4257 and Proxima Centauri, already studied in the [echo project](../echoes/findings.md). These are peak bins and adjacent peaks can belong to one flare. Lower samples on either side can still survive.

| TESS visits | Usable slow samples | Exactly 512 | Positive peaks at 512 | With fast coverage | With fast support | Supported positives at flag 0 |
|---|---:|---:|---:|---:|---:|---:|
| [First seven](first_peaks.csv) | 120,525 | 110 | 59 | 28 | 25 | 50 |
| [Next nine](later_peaks.csv) | 160,042 | 183 | 95 | 61 | 58 | 114 |

Support requires two successive strong 20 s readings, compatible integrated excess and a quiet sky estimate. The clock uses the numbered spacecraft exposures and independently checks the times after removing light-travel corrections. We kept quality 0 or exactly 512, required six complete fast samples, and needed a baseline on both time scales. Of 154 flagged positive peaks 65 lacked this coverage. Failure of coverage says nothing about a particular peak.

* With the fast observations shifted by ±1, 2 and 3 hours, the largest number supporting the flagged peaks was zero in the [first set](first_shifts.csv) and two in the [second](later_shifts.csv). Both sets met the prediction. Time shifts do not test artifacts shared by both products.
* All three fields contributed, with 43, 15 and 25 supported flagged peaks respectively. Corrected flux was also above its baseline in 82 of 83. None had a centroid displacement above five combined local scales. The sum of fractional excesses over these single peak bins was 1.014 out of 5.549, or 18.3%. This equally weights fractional excess and ignores stellar luminosity and flare duration.
* A strict zero-only selection in **both** products retained 45 of 75 positives in the first set and 100 of 172 in the second. These counts apply to fixed peaks, without searching again after masking.

## A false dip before a flare

Nine negative excursions also had fast support. In a retrospective [baseline check](wings.csv) we used each side of the window in isolation, requiring eight baseline samples on each side. **None of nine** passed against both sides. For example, AP Col cadence 696918 looked 15.3 scales low, but was only 1.2 below its earlier level. A large flare began in the next bin. A centered median can produce a false precursor in both time series from the same instrument. The same check retained 61 of 83 flagged and 148 of 164 unflagged positive peaks. One negative excursion lacked adequate earlier coverage.

## How short is too short?

Added exponential pulses with 1% peak amplitude and 30 s decay passed in only **7/1,519** covered trials. At 120 s decay that rose to **477/1,482**. At 5% the two rates were 1,086/1,507 and 1,450/1,491. Each case started with 2,048 draws including gaps. We used the bin receiving the largest noiseless signal and required a local peak there. The injections leave flags unchanged and omit onboard clipping. [First](first_recovery.csv) · [Later](later_recovery.csv)

## Reproduction

In the [project environment](../requirements.txt) run `python fetch.py`, `python measure.py first`, `python measure.py later`, `python audit.py` and `python plot.py`. The two archive manifests supply SHA-256 values. The saved peak and shifted tables alone suffice for `python -c "from audit import check; check()"` together with the recovery tables.
