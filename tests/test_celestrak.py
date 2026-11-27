import io
import json
import urllib.error

import pytest

from debris import celestrak


class FakeResponse(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, *a):
        pass


@pytest.fixture
def cache(tmp_path, monkeypatch):
    monkeypatch.setattr(celestrak, "DATA_DIR", tmp_path)
    return tmp_path


def test_second_call_uses_the_cache_and_does_not_download_again(cache, monkeypatch):
    calls = []

    def fake(req, timeout):
        calls.append(req.full_url)
        return FakeResponse(json.dumps([{"NORAD_CAT_ID": 1}]).encode())

    monkeypatch.setattr(celestrak.urllib.request, "urlopen", fake)
    assert celestrak.fetch_gp(group="iridium-33-debris") == [{"NORAD_CAT_ID": 1}]
    assert celestrak.fetch_gp(group="iridium-33-debris", refresh=True) == [{"NORAD_CAT_ID": 1}]
    assert len(calls) == 1
    assert "FORMAT=json" in calls[0] and "GROUP=iridium-33-debris" in calls[0]


def test_http_error_is_reported_not_retried(cache, monkeypatch):
    calls = []

    def fake(req, timeout):
        calls.append(1)
        raise urllib.error.HTTPError(req.full_url, 403, "Forbidden", {}, None)

    monkeypatch.setattr(celestrak.urllib.request, "urlopen", fake)
    with pytest.raises(celestrak.CelesTrakError):
        celestrak.fetch_gp(catnr=25544)
    assert len(calls) == 1


def test_404_is_cached_as_no_data(cache, monkeypatch):
    calls = []

    def fake(req, timeout):
        calls.append(1)
        raise urllib.error.HTTPError(req.full_url, 404, "Not Found", {}, None)

    monkeypatch.setattr(celestrak.urllib.request, "urlopen", fake)
    assert celestrak.fetch_gp(catnr=100790, first=True) == []
    assert celestrak.fetch_gp(catnr=100790, first=True) == []
    assert len(calls) == 1
