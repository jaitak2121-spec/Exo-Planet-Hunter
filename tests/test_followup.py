import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from science.vetting import followup


def test_localizes_offset_dimming(tmp_path, monkeypatch):
    t = np.arange(-.3, 4.31, .005)
    cube = np.ones((len(t), 3, 3), dtype="float32") * 100
    cube[np.abs(t - np.rint(t)) < .05, 0, 2] -= 10
    table = fits.BinTableHDU.from_columns([
        fits.Column(name="TIME", format="D", array=t),
        fits.Column(name="QUALITY", format="J", array=np.zeros(len(t))),
        fits.Column(name="FLUX", format="9E", dim="(3,3)", array=cube),
    ])
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [2, 2]
    wcs.wcs.crval = [20, -10]
    wcs.wcs.cdelt = [-.005, .005]
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    aperture = fits.ImageHDU(np.ones((3, 3)), header=wcs.to_header(), name="APERTURE")
    primary = fits.PrimaryHDU()
    primary.header.update(TICID=1, SECTOR=1, RA_OBJ=20, DEC_OBJ=-10)
    path = tmp_path / "example.fits"
    fits.HDUList([primary, table, aperture]).writeto(path)
    monkeypatch.setattr(followup, "OUT", tmp_path)
    result = followup.pixels(dict(tic=1, sector=1, target="synthetic", period_days=1,
                                  epoch_btjd=0, duration_hours=2.4), path)
    assert result["events"] == 5
    assert result["leave_one_out_xy"] == [[2, 0]] * 5
    assert result["peak_xy"] == [2, 0]
    np.testing.assert_allclose(result["offset_pixels"], np.sqrt(2))
