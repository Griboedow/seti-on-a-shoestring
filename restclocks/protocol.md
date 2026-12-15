# Do distant stars keep the same clock in their own rest frames?

Two unrelated stars could host the same optical signalling sequence. Their different radial velocities would make identical local periods look slightly different here. Try the entire [Gaia DR4 eclipsing-binary catalogue](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/ssec_dm_vari_eclipsing_binary.html). Artificial shutters could be classified as eclipses. Real binary stars, sampling aliases and blended sources should dominate.

**Prior work.** [Binary timing markers](https://www.mdpi.com/2674-0346/4/4/19) and [external synchronization events](https://arxiv.org/abs/2308.00066) schedule observations. Our [radio study](../network/findings.md) tested a common carrier. Here the prediction is that a pattern of two optical dips and their interval recurs across distant directions **after** a velocity correction. We found no published test of this combination. We checked the public schemas and began downloading the photometric table before this plan. No pair scores or radial velocities have been inspected for this test.

## Selection

Match source IDs to [Gaia velocity statistics](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/ssec_dm_vari_rad_vel_statistics.html). Record counts at each cut. Keep 0.2–30 day models with at least 30 photometric visits, positive frequency error, global ranking ≥0.45, at least eight selected velocities, |median velocity| ≤300 km/s and scaled velocity MAD ≤15 km/s. Keep combined uncertainty ≤8 km/s. Require two finite positive eclipse durations and depths, with finite phases reduced modulo one cycle.

- Write y = c ln(f) and x = y + v, with c = 299792.458 km/s, f in cycles/day and positive v receding. Adopt s² = (c σf / f)² + (1.2533 MAD / √N)² + 1² in velocity units. This is a working tolerance. Binary motion can bias the median velocity.
- Compare distinct order-0 HEALPix faces from source IDs and require |Δy| between 20 and 640 km/s. For the pattern require primary and secondary widths and the secondary/primary depth ratio to match within a factor 1.3, and unsigned shorter separation of the two minima to agree within 0.025 cycles. These broad cuts allow fitting errors.
- Count matched pairs with |Δx| ≤ √(s₁²+s₂²). Also count the strongest network as the maximum number of distinct **other faces** reached by clock matches from any one star. Require at least three other faces for a network.

## Controls

Shuffle velocities 4,999 times within sky face, scatter bin (below 5 km/s or above) and adjacent groups of 24 stars sorted by period, joining a final group of fewer than 12 to its predecessor. Keep photometric properties and error scales fixed. Count ties and the observation in each upper rank. Require ≤0.025 per statistic. Report the reversed velocity correction as a control. Neither a single pair nor an uncorrected frequency pile-up counts.

Assess power by imposing shared clocks on real stars in distinct faces, propagating each host velocity with the opposite sign and perturbing by its estimated error. Copy the eclipse pattern, retaining measurement uncertainty. Report the impact of missed matches and chance networks. Any apparent excess needs independent periods, velocities and a sky-alias check.
