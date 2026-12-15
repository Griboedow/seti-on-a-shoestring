# Gaia quality flags

In the first four-source batch inspected, three optical peaks carried PhotPipe bit 7 throughout. [ESA's definition](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry_ccd.html) distinguishes rejection from the **source mean** (128) from prior quality filtering (64). Excluding 128 preferentially removes the flares. Before opening the target TESS observations, allow 128 alone and record its frequency. Reject other PhotPipe bits. Allow acquisition bit 6 for window width. Test sensitivity to excluding mean outliers separately.

For the geometry screen require >12 pixels from the chip boundary, use the deeper overlap for two events on two cameras, and restrict BP−RP to −0.2 through 3.5 for the magnitude model.
