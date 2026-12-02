"""Small, bounded public downloads and atomic local artifact writes."""

from datetime import UTC, datetime
from hashlib import file_digest, sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
import json
import os

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


def utc_now():
    return datetime.now(UTC).isoformat()


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, sha256).hexdigest()


def write_bytes(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            stream.write(content)
            stream.close()
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)


def write_json(path, contents):
    write_bytes(path, (json.dumps(contents, indent=2, allow_nan=False) + "\n").encode())


def get_public(url, *, params=None, limit):
    retry = Retry(total=2, backoff_factor=0.5, status_forcelist=(429, 500, 502, 503, 504),
                  respect_retry_after_header=False)
    with requests.Session() as session:
        session.mount("https://", HTTPAdapter(max_retries=retry))
        with session.get(url, params=params, timeout=(8, 30), stream=True) as response:
            response.raise_for_status()
            content = bytearray()
            for chunk in response.iter_content(chunk_size=65536):
                content.extend(chunk)
                if len(content) > limit:
                    raise ValueError(f"Response exceeded {limit} bytes")
            return bytes(content), response.url
