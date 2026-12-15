# Reading the Gaia DR4 epoch files by byte range

The [scan-pair test](../protocol.md) needs six photometric fields and three astrometric fields for the 40 fainter stars in [systems.csv](../systems.csv). The ESA bulk archive provides [EpochPhotometry](https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/_MD5SUM.txt) and [EpochAstrometryGoldenSample](https://cdn.gea.esac.esa.int/Gaia/gdr4/Golden_sample/EpochAstrometryGoldenSample/_MD5SUM.txt). The [archive description](https://cdn.gea.esac.esa.int/Gaia/gdr4/_readme.txt) limits the latter to G < 16. All 40 fainter components meet that limit.

## Reproduce the extraction

Use the [repository requirements](../../requirements.txt) and PyArrow 26.0.1. The reference run used Python 3.14.3. Run these commands from `scanpairs/` with ordinary Python assertion checks enabled.

```sh
python -m pip install pyarrow==26.0.1
python bulk/selftest.py
python bulk/retrieve.py --all --resume
python bulk/audit.py
python bulk/verify.py --fetch 1 2
python compare.py --bulk
```

For a pilot use `python bulk/retrieve.py --pairs 1 2`. Omitting both selectors requests pair 1 alone. The program accepts only pair numbers from the existing list and always uses the fainter component's `dr42`. The two independent DataLink requests per pilot star in `verify.py` are optional for the main analysis. A timeout there leaves the bulk extraction intact.

`bulk/scratch/` holds local manifests, a retrieval log and reduced FITS files named `<source_id>_<product>.fits`. The reduced files retain 64-bit integer identifiers. They use 64-bit floats for measurements and G sample counts, with missing values represented as NaN. Astrometry retains the within-transit scan angles. Only [compare.py](../compare.py) combines angles and applies scientific cuts. DataLink originals have the separate prefix `datalink_`.

## What goes over the network

1. Read the two ESA checksum lists. Form the level-12 region string from the upper bits of each source identifier. The first symbol is the hexadecimal base pixel, followed by 12 successive pairs of bits written in base four. Include every file whose region is a prefix of that string.
2. Read the final 64 KiB of each candidate file and check every row group's source-ID interval. This avoids assumptions about ordering between files. Use the source column index to locate possible pages, then compute exact row indices by 64-bit integer equality.
3. Use each requested column's [Parquet offset index](https://parquet.apache.org/docs/file-format/pageindex/) to read only intersecting compressed pages and any required dictionary. PyArrow decodes each page in a temporary in-memory Parquet container. The selected rows are gathered in Arrow before conversion to Python values. Pages inevitably contain other rows, which are discarded in memory. No other stars' time series are saved.
4. Require HTTP 206 and the requested byte interval. Each range is capped at 8 MiB. The program refuses a whole-file response. It verifies the local FITS after writing and records SHA-256 for the reduced file. A partial read cannot verify the archive's whole-file MD5.

[compact.py](compact.py) handles the subset of [Thrift Compact Protocol](https://github.com/apache/thrift/blob/master/doc/specs/thrift-compact-protocol.md) used for these [Parquet metadata structures](https://github.com/apache/parquet-format/blob/master/src/main/thrift/parquet.thrift). It checks that each footer can be decoded and re-encoded byte for byte. The offline test uses synthetic nested lists, missing values and a source crossing pages and row groups for both V1 and V2 data pages.

## Reference run

| Product | Sources | Rows | HTTP ranges | Range payload |
|---|---:|---:|---:|---:|
| EpochPhotometry | 40 | 3,177 | 1,156 | 68,077,612 bytes |
| EpochAstrometryGoldenSample | 40 | 3,316 | 561 | 63,739,363 bytes |

All 3,177 photometric transit IDs have an astrometric counterpart for the same source, before any cuts on measurement quality or finite angles. The successful extraction calls took 169.86 seconds in total on this connection, excluding setup, exploratory probes and DataLink verification. The two checksum lists added 4,894,497 bytes once. Times and request counts can vary with the service.

[ranges.csv](ranges.csv) identifies the source files and zero-based row groups after `#`, the reduced FITS hashes and the range counts for each extraction. `audit.py` checks all 80 products against those reference files and verifies identifier uniqueness. The reference run used these SHA-256 hashes for the checksum lists.

| List | SHA-256 |
|---|---|
| EpochPhotometry | `7936c9bc6539b0c59c296fb204118fa5b2602d534b09a2eda7a513bbd37def4a` |
| EpochAstrometryGoldenSample | `bfa09b0f6ceaebf5d3b8eaaf489fc7e4615df5fed2b4158f21912ea125f52e66` |

For pairs 1 and 2, [verify.py](verify.py) obtained all four original FITS through [ESA DataLink](https://gea.esac.esa.int/data-server/data) with `VALID_DATA=false`. Sorting by transit ID, all six photometry fields and all three astrometry fields agreed exactly, including missing values and the arrays of scan angles. Pair 1 had 60 rows in each product. Pair 2 had 70 photometric and 71 astrometric rows. This checks two delivery paths for the same Gaia observations. It gives no independent measurement of the stars and does not establish exact DataLink agreement for the remaining 38 stars.
