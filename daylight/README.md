# When a star stays faint for days

**Palomar recorded five real losses that TESS saw too.** They belong to the known eclipsing binary [CSS_J172553.1+611715](https://www.aavso.org/vsx/index.php?view=detail.top&oid=389861). During the intervening hours the star brightened again. Two faint nights can sample successive eclipses of a binary with a 27-hour period.

The [previous search](../isolated/baseline/findings.md) missed all 92 simulated two-day dimmings. We changed how we measure normal light, then tested the duration of actual events. **No case provided robust evidence of a new, continuous 48-hour dimming.** Sparse sampling, interruptions and shallow ingress still limit what we can rule out.

![Palomar exposures and the intervening TESS measurements for the known binary](palomar/palomar.png)

## Five checks

| Question | Result |
|---|---|
| [Did stars stay faint between Palomar visits?](palomar/findings.md) | Five pairs with endpoints at least 48 h apart had a brighter observation between them. The 26.4 h pair above came from a separate search of adjacent nights. |
| [Did any of eleven Gaia and TESS dips last two days?](spans/findings.md) | Eight had brighter measurements on both sides within 10–16 h. Two were unresolved. A possible 104 h deficit changed sign when the reference changed. |
| [Did K2 really lose 22.84% of a star's light?](k2/findings.md) | Enlarging the measurement area recovered the flux. Palomar did not observe the critical interval. |
| [Can TESS lose a dip during ingress?](survey/findings.md) | Requiring a deep first and last bin missed almost all 10% two-day injections. Moving inward also admitted shorter events. |
| [How far away should we measure normal light?](recovery/findings.md) | Using images 60–70 h away recovered 49 of 92 artificial two-day dips. Using 120–130 h recovered 45 of 92 even at six days, at the cost of more missing coverage. |

Palomar also saw [KIC 11775689 during the TESS interruption](survey/findings.md#a-crowded-exception). The simple TESS aperture lost 5–6% at both edges. Near the middle of the break both ground bands were consistent with normal light. One night can test a predicted deep, continuous loss even though it cannot determine what happened throughout the break.

## What counts as evidence?

A second telescope can confirm a loss at an instant. Its measurements between instants can also disprove continuity. Two reductions of one camera cannot provide that independence. The artificial dimmings above test selection and measurement. They are separate from the observed events. None warrants a technosignature report.

Run `python daylight/verify.py` from the repository root with the [pinned packages](../requirements.txt). The [runner](verify.py) checks all five studies offline. Each report links its fixed predictions, later diagnostics, data and rebuild instructions.

[Project](../README.md) · [Results](../RESULTS.md) · [Prior work](../SKIPPED.md)
