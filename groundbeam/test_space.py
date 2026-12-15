"""Synthetic in-memory light curves and a mock S3 listing. No network."""
import hashlib
import io
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from astropy.io import fits
import numpy as np

import space

MID = 2000.
ROW = dict(TIC=1, sector=12, btjd=MID)
URL = space.BUCKET + 'tess/public/tid/s0012/0000/0000/0000/0001/test-s_lc.fits'


def fake():
    seconds = (np.arange(400)-199.5)*120.
    h = fits.PrimaryHDU()
    h.header.update(TICID=1, SECTOR=12, CAMERA=2, CCD=3, RA_OBJ=123., DEC_OBJ=45.,
                    TEFF=3600., TESSMAG=10.)
    a = np.where(seconds < 0, 100., 110.)
    a[199:201] = [125., 130.]
    b = np.where(seconds < 0, 210., 200.)
    b[199:201] = [260., 240.]
    cols = dict(TIME=MID+seconds/space.DAY, CADENCENO=np.arange(400), QUALITY=np.zeros(400, int),
                SAP_FLUX=a, PDCSAP_FLUX=b, SAP_FLUX_ERR=np.ones(400), PDCSAP_FLUX_ERR=np.ones(400)*2)
    tab = fits.BinTableHDU.from_columns([
        fits.Column(name=k, format='D' if v.dtype.kind=='f' else 'J', array=v) for k, v in cols.items()])
    tab.header.update(TIMEDEL=120./space.DAY, BJDREFI=2457000, BJDREFF=0., TIMESYS='TDB',
                      TIMEREF='SOLARSYSTEM', TIMEPIXR=.5, CROWDSAP=.8, FLFRCSAP=.75)
    return fits.HDUList([h, tab])


def raw(h):
    fp = io.BytesIO()
    h.writeto(fp)
    return fp.getvalue()


def result(h, dt=0.):
    with patch.object(space, '_acquire', return_value=(URL, raw(h))):
        return space.measure(dict(ROW, btjd=MID+dt/space.DAY))


class SpaceTest(unittest.TestCase):
    def test_lower(self):
        h = fake()
        v = result(h)
        self.assertEqual(v['status'], 'ok')
        self.assertEqual([v[f'cad{k}'] for k in range(4)], [198, 199, 200, 201])
        self.assertEqual((v['sap_n_before'], v['pdc_n_after']), (150, 150))
        self.assertAlmostEqual(v['sap_lower'], 123./110-1)
        self.assertAlmostEqual(v['pdc_lower'], 236./210-1)
        self.assertEqual(v['lower'], v['sap_lower'])
        self.assertEqual(v['sap_scatter'], 0.)
        self.assertEqual(v['teff'], 3600.)
        self.assertEqual(v['crowd'], .8)
        # A larger error can make the brighter point the limiting one.
        h[1].data['SAP_FLUX_ERR'][200] = 15.
        self.assertAlmostEqual(result(h)['lower'], 100./110-1)

    def test_scatter(self):
        h = fake()
        h[1].data['SAP_FLUX'][:170] += np.tile([-3., 3.], 85)
        h[1].data['SAP_FLUX'][230:] += np.tile([-3., 3.], 85)
        v = result(h)
        self.assertAlmostEqual(v['sap_scatter'], 3.*1.4826)
        self.assertAlmostEqual(v['lower'], (125.-6.*1.4826)/110.-1)

    def test_cuts(self):
        h = fake()
        self.assertEqual(result(h, 45.)['status'], 'ok')
        self.assertEqual(result(h, -45.)['status'], 'ok')
        self.assertEqual(result(h, 46.)['status'], 'not_bracketed')
        h[1].header['CROWDSAP'] = .7999
        self.assertEqual(result(h)['status'], 'crowding')
        h[1].header['CROWDSAP'] = .95
        h[1].data['QUALITY'][198] = 8
        self.assertEqual(result(h)['status'], 'quality')
        h[1].data['QUALITY'][198] = 0
        h[1].data['PDCSAP_FLUX'][201] = np.nan
        self.assertEqual(result(h)['status'], 'pdc_masked')
        h[1].data['TIME'][199] = np.nan
        self.assertEqual(result(h)['status'], 'missing_time')
        h = fake()
        h[1].data['CADENCENO'][201:] += 1
        self.assertEqual(result(h)['status'], 'cadence_gap')
        h = fake()
        h[1].data['TIME'][198] -= 4./space.DAY
        self.assertEqual(result(h)['status'], 'cadence_gap')
        h = fake()
        h[1].data['PDCSAP_FLUX_ERR'][:110] = np.nan
        self.assertEqual(result(h)['status'], 'ok')
        h[1].data['PDCSAP_FLUX_ERR'][110] = np.nan
        self.assertEqual(result(h)['status'], 'pdc_flanks')

    def test_acquisition(self):
        data = raw(fake())
        key = URL.removeprefix(space.BUCKET)
        xml = f"""<ListBucketResult xmlns="http://s3.amazonaws.com/doc/2006-03-01/">
            <IsTruncated>false</IsTruncated><Contents><Key>{key}</Key>
            <Size>{len(data)}</Size><ETag>"{hashlib.md5(data).hexdigest()}"</ETag></Contents>
            <Contents><Key>{key.replace('_lc', '_tp')}</Key></Contents></ListBucketResult>"""
        client = Mock()
        client.get.side_effect = [Mock(content=xml.encode()), Mock(content=data)]
        scratch = space.ROOT/'scratch'
        scratch.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=scratch) as tmp, patch.object(space, 'CACHE', Path(tmp)), \
                patch.object(space, '_client', return_value=client):
            first = space.measure(SimpleNamespace(**ROW))
            second = space.measure(ROW)
            self.assertEqual(first['status'], 'ok')
            self.assertEqual(first['sha256'], hashlib.sha256(data).hexdigest())
            self.assertEqual(second['url'], URL)
            self.assertEqual(second['tpf_url'], URL.replace('_lc', '_tp'))
            self.assertEqual(second['lower'], first['lower'])
            self.assertEqual(client.get.call_count, 2)


if __name__ == '__main__':
    unittest.main()
