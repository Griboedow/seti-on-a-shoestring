# A dimmer with no warm payoff

**One of 27 stars faded enough in both optical bands. Its two infrared measurements moved the wrong way.** The decline of C40 appears on two detectors. The expectation that the missing light would promptly reappear as isotropic 800 K heat failed by a wide margin. C40 is already a suspected active variable.

![C40 faded in ZTF g and r through 2023. The 800 K model predicts gains of 0.678 and 0.970 mJy. NEOWISE measured small decreases.](balance.png)

[Plan](plan.md) · [Endpoint medians](blocks.csv) · [All comparisons](test.csv) · [Calibration check](local.md) · [Five searches](../README.md)

## What would the heat have looked like?

We used the [Contardo & Hogg sample](https://arxiv.org/abs/2403.18941) and predicted the change between 2019–20 and 2023 to mid-2024. Of the 53 stars, 35 were north of the declination cut. Eight had too little usable ZTF coverage. All 35 met the infrared visit requirement. We kept a single ZTF object ID per band for the primary test. This compares blocks of time and allows a check in the intervening years. It cannot resolve short delays.

For C40 (Gaia DR3 2256421065353454464, AllWISE J183541.27+643230.3), the r flux fell **7.77 ± 0.74%** and g fell **8.67 ± 0.83%**. These changes agree within the gray tolerance. [Annual medians](annual.csv) show a decline already evident in 2023. Only two qualifying NEOWISE visits, both in 2023, contribute to the last block for this star. We do not extrapolate its infrared trend into 2024.

| Change at C40 (mJy) | Measured | 500 K | 800 K primary | 1200 K |
|---|---:|---:|---:|---:|
| W1, 3.4 µm | −0.020 ± 0.018 | +0.132 | +0.678 | +0.814 |
| W2, 4.6 µm | −0.035 ± 0.016 | +0.583 | +0.970 | +0.737 |

The r loss x fixes the input power. For photospheric flux density F, stellar temperature T and heat temperature H the predicted gain is

`x F [(T/H)^4 Bν(H)/Bν(T) − 1]`.

The fourth power normalizes radiated power, and the subtraction accounts for lost photospheric light. We used the authors' expected W1 and W2 magnitudes, their Gaia temperature (4,982 K at C40) and monochromatic Planck functions. The graph includes propagated r uncertainty and a 20% allowance on predictions. The reported infrared errors include visit scatter. Removing the field correction gives −0.023 and −0.038 mJy. We need no significant infrared *decrease* to reject a predicted strong increase. No other star passed the optical cuts, and none of the 27 showed two gains above the required errors.

## Does the optical decline belong to C40?

The authors [flagged it as a possible RS CVn variable](https://arxiv.org/pdf/2403.18941#page=12). Changing starspot coverage is plausible. Similar losses in two filters alone cannot establish opacity or its cause.

* No other source within 90 arcsec met our comparison cuts. The [supplemental check](local.md) used the same target in overlapping ZTF field 826 on CCD 13, and ten somewhat more distant references per band on the primary CCD. Both fields share the telescope and processing.
* C40 faded by 0.099 and 0.088 mag in g and r on field 827, and 0.101 and 0.085 mag on field 826. The wider [comparison medians](control.csv) changed by only +0.0017 and +0.0004 mag. A common shift of this size cannot explain the decline. A very local bias remains possible.

## Sensitivity

| Imposed optical loss and matched heat | Sign flips on real differences | Gaussian errors |
|---|---:|---:|
| 3% | 45.4% | 46.9% |
| 5% | 92.6% | 95.1% |
| 10% | 96.3% | 95.4% |

The [recovery table](recovery.csv) enumerates four sign combinations per object and 16,384 Gaussian draws per object at each setting. In the first experiment both optical signs change together, independently of both infrared signs. No zero or optical-only control passed. These are endpoint tests conditional on the chosen sample and fixed uncertainties. They cannot establish completeness for a growing structure. Our thermal model assumes a nearly unobscured start, a steady star and a loss in our direction representative of the whole sky. Patchy dust can block our view while absorbing little total power. Cold or directed emission could escape. We have no direct bolometric measurement.

## Reproduce

From the repository root run `python blind/balance/verify.py` for the offline arithmetic and recovery checks. For an archive rebuild run the commands below with the [repository dependencies](../../requirements.txt). [ZTF light curves](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html) are served by IRSA. See the [request ledger](ztf.csv) and [control hashes](control.sha256). The infrared input is the [earlier NEOWISE reduction](../../switching/late_visits.csv). The raw catalog and public survey endpoints can change.

```sh
python blind/download.py
python blind/balance/measure.py
python blind/balance/references.py
python blind/balance/diagram.py
python blind/balance/verify.py
```
