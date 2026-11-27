import hashlib
import json
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
GP_URL = "https://celestrak.org/NORAD/elements/gp.php"
GP_FIRST_URL = "https://celestrak.org/NORAD/elements/gp-first.php"
SATCAT_URL = "https://celestrak.org/satcat/records.php"
MAX_AGE_S = 2 * 3600  # CelesTrak updates every 2 hours; a cached file is reused unless refresh is asked for and it is older

GROUPS = {
    "fengyun-1c": "fengyun-1c-debris",
    "cosmos-2251": "cosmos-2251-debris",
    "iridium-33": "iridium-33-debris",
}


class CelesTrakError(RuntimeError):
    pass


def _cache_path(url, params):
    key = urllib.parse.urlencode(sorted(params.items()))
    stem = "".join(c if c.isalnum() or c in "-_" else "_" for c in key)[:60]
    digest = hashlib.sha1(f"{url}?{key}".encode()).hexdigest()[:8]
    return DATA_DIR / "cache" / f"{stem}_{digest}.json"


def _get(url, params, refresh=False):
    path = _cache_path(url, params)
    if path.exists():
        fresh = time.time() - path.stat().st_mtime < MAX_AGE_S
        if fresh or not refresh:
            return json.loads(path.read_text())
    full = f"{url}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(full, headers={"User-Agent": "space-debris-research-script"})
    try:
        with urllib.request.urlopen(req, timeout=60) as resp:
            text = resp.read().decode()
    except urllib.error.HTTPError as e:
        if e.code == 404:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("[]")
            return []
        raise CelesTrakError(f"CelesTrak returned HTTP {e.code} for {full}; not retrying") from e
    data = json.loads(text) if text.strip() else []
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return data


def fetch_gp(group=None, catnr=None, first=False, refresh=False):
    params = {"FORMAT": "json"}
    if group:
        params["GROUP"] = group
    if catnr:
        params["CATNR"] = str(catnr)
    return _get(GP_FIRST_URL if first else GP_URL, params, refresh)


def fetch_satcat(**query):
    params = {k.upper(): str(v) for k, v in query.items()}
    params["FORMAT"] = "json"
    return _get(SATCAT_URL, params)
