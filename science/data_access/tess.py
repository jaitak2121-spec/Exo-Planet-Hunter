"""MAST SPOC target light curves and original FITS photometry."""

from dataclasses import dataclass
from hashlib import sha256
from io import BytesIO
import json
import re

from astropy.io import fits
import numpy as np

from science.storage import digest, get_public, utc_now, write_bytes, write_json

MAST = "https://archive.stsci.edu/missions/tess/tid"
BTJD_OFFSET = 2457000
PHOTOMETRY = ("SAP_FLUX", "SAP_FLUX_ERR", "PDCSAP_FLUX", "PDCSAP_FLUX_ERR")
PRIMARY_KEYS = (
    "TELESCOP", "ORIGIN", "PROCVER", "DATA_REL", "TICID", "SECTOR",
    "CAMERA", "CCD", "OBJECT", "RA_OBJ", "DEC_OBJ", "DATE-OBS", "DATE-END",
)
CURVE_KEYS = (
    "TIMESYS", "TIMEREF", "BJDREFI", "BJDREFF", "TIMEDEL", "TIMEUNIT",
    "TSTART", "TSTOP", "FRAMETIM", "NUM_FRM", "CADENCE", "EXPOSURE",
    "CROWDSAP", "FLFRCSAP",
)


@dataclass
class Observation:
    time: np.ndarray
    quality: np.ndarray
    cadence: np.ndarray
    photometry: dict
    headers: dict


def discover(tic, sector, cadence_seconds=120):
    """Use Lightkurve's Astroquery-backed MAST search, scoped to one TIC and sector."""
    from lightkurve import search_lightcurve
    return search_lightcurve(f"TIC {tic}", mission="TESS", author="SPOC",
                             sector=sector, exptime=cadence_seconds).table


def product_url(tic, sector, product):
    target = f"{tic:016d}"
    sector_code = f"s{sector:04d}"
    if not re.fullmatch(rf"tess\d{{13}}-{sector_code}-{target}-\d{{4}}-[a-z]_lc\.fits", product):
        raise ValueError("Expected a SPOC light-curve filename matching the TIC and sector")
    groups = "/".join(target[i:i + 4] for i in range(0, 16, 4))
    return f"{MAST}/{sector_code}/{groups}/{product}"


def read_fits(source, spec):
    with fits.open(source, memmap=False) as hdus:
        hdus.verify("exception")
        primary = hdus[0].header
        curve = hdus["LIGHTCURVE"]
        header = curve.header
        if (primary.get("TELESCOP"), primary.get("TICID"), primary.get("SECTOR")) != (
            "TESS", spec["tic"], spec["sector"]
        ):
            raise ValueError("FITS mission, TIC, or sector does not match configuration")
        if (header.get("TIMESYS"), header.get("TIMEREF"), header.get("BJDREFI"),
                header.get("BJDREFF"), header.get("TIMEUNIT")) != ("TDB", "SOLARSYSTEM", BTJD_OFFSET, 0, "d"):
            raise ValueError("Unsupported FITS time convention; expected BTJD (TDB, barycentric)")
        cadence = header["TIMEDEL"] * 86400
        if not np.isclose(cadence, spec["cadence_seconds"], rtol=0, atol=1):
            raise ValueError(f"FITS cadence {cadence:.3f} s does not match configuration")
        metadata = {key: primary[key] for key in PRIMARY_KEYS if key in primary}
        metadata.update({key: header[key] for key in CURVE_KEYS if key in header})
        metadata["nominal_cadence_seconds"] = float(cadence)
        table = curve.data
        return Observation(
            np.array(table["TIME"], dtype=float), np.array(table["QUALITY"], dtype=np.int64),
            np.array(table["CADENCENO"], dtype=np.int64),
            {key: np.array(table[key], dtype=float) for key in PHOTOMETRY}, metadata,
        )


def fetch(spec, cache, *, offline=False, expected_sha256=None):
    product = spec["product"]
    url = product_url(spec["tic"], spec["sector"], product)
    path = cache / product
    sidecar = cache / f"{product}.json"
    if path.exists() and sidecar.exists():
        meta = json.loads(sidecar.read_text())
        actual = digest(path)
        if meta["source_url"] != url or meta["sha256"] != actual:
            raise ValueError(f"Cache identity or checksum mismatch for {path}")
        if expected_sha256 is not None and actual != expected_sha256:
            raise ValueError(f"Archived FITS checksum mismatch for {product}")
        return read_fits(path, spec), meta
    if offline:
        raise FileNotFoundError(f"No verified FITS and provenance in {cache}")
    content, retrieved_url = get_public(url, limit=32 * 1024**2)
    if expected_sha256 is not None and sha256(content).hexdigest() != expected_sha256:
        raise ValueError(f"Archived FITS checksum mismatch for {product}")
    observation = read_fits(BytesIO(content), spec)
    write_bytes(path, content)
    meta = {
        "data_kind": "observational", "mission": "TESS", "author": "SPOC",
        "product": product, "source_url": url, "retrieved_url": retrieved_url,
        "retrieved_at_utc": utc_now(), "sha256": digest(path),
        "size_bytes": len(content), "fits_headers": observation.headers,
    }
    write_json(sidecar, meta)
    return observation, meta
