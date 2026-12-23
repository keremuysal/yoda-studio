import os

import pytest
import requests

from yoda_core.pdb_io import FetchError, classify_code, fetch_structure


class Resp:
    def __init__(self, status=200, text="", payload=None):
        self.status_code, self.text, self._payload = status, text, payload

    def json(self):
        if self._payload is None:
            raise ValueError("no json")
        return self._payload


class FakeSession:
    def __init__(self, routes):
        self.routes, self.calls = routes, []

    def get(self, url, timeout=None, headers=None):
        self.calls.append(url)
        for key, resp in self.routes.items():
            if key in url:
                return resp() if callable(resp) else resp
        return Resp(404)


PDB_TEXT = "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C\n"


@pytest.mark.parametrize("code,kind", [
    ("1CRN", 'pdb'), ("1crn", 'pdb'), ("6LU7", 'pdb'),
    ("P69905", 'uniprot'), ("Q8N158", 'uniprot'), ("A0A0C5B5G6", 'uniprot'),
    ("", None), ("ABC", None), ("../..", None), ("12345", None), ("1CR/", None),
])
def test_classify_code(code, kind):
    assert classify_code(code) == kind


def test_pdb_download_cached_and_not_repeated(tmp_path):
    s = FakeSession({"1CRN.pdb": Resp(200, PDB_TEXT)})
    r1 = fetch_structure("1crn", session=s, cache_path=str(tmp_path))
    assert r1.label == "1CRN" and not r1.from_cache and r1.filename == "1CRN.pdb"
    r2 = fetch_structure("1CRN", session=s, cache_path=str(tmp_path))
    assert r2.from_cache and r2.text == PDB_TEXT and len(s.calls) == 1


def test_falls_back_to_mmcif_when_pdb_format_missing(tmp_path):
    s = FakeSession({"9XYZ.pdb": Resp(404), "9XYZ.cif": Resp(200, "data_9XYZ\n")})
    r = fetch_structure("9xyz", session=s, cache_path=str(tmp_path))
    assert r.filename == "9XYZ.cif"


def test_not_found_and_server_error_messages(tmp_path):
    with pytest.raises(FetchError, match="not found"):
        fetch_structure("1ABC", session=FakeSession({}), cache_path=str(tmp_path))
    with pytest.raises(FetchError, match="HTTP 500"):
        fetch_structure("1ABC", session=FakeSession({"1ABC.pdb": Resp(500)}), cache_path=str(tmp_path))


def test_invalid_code_rejected_before_any_request(tmp_path):
    s = FakeSession({})
    with pytest.raises(FetchError):
        fetch_structure("../etc", session=s, cache_path=str(tmp_path))
    assert s.calls == []


def test_alphafold_lookup_flow(tmp_path):
    s = FakeSession({
        "api/prediction/P69905": Resp(200, payload=[{"pdbUrl": "https://example.org/AF-P69905-F1-model_v4.pdb"}]),
        "AF-P69905-F1-model_v4.pdb": Resp(200, PDB_TEXT),
    })
    r = fetch_structure("p69905", session=s, cache_path=str(tmp_path))
    assert r.is_alphafold and r.label == "AF-P69905"
    r2 = fetch_structure("P69905", session=s, cache_path=str(tmp_path))
    assert r2.from_cache and len(s.calls) == 2


def test_alphafold_unknown_accession(tmp_path):
    with pytest.raises(FetchError, match="No AlphaFold"):
        fetch_structure("P00000", session=FakeSession({"api/prediction": Resp(404)}), cache_path=str(tmp_path))


def test_network_errors_become_fetch_errors(tmp_path):
    class Boom:
        def get(self, *a, **k):
            raise requests.ConnectionError("down")

    with pytest.raises(FetchError, match="Network error"):
        fetch_structure("1ABC", session=Boom(), cache_path=str(tmp_path))


def test_empty_cache_file_is_ignored(tmp_path):
    (tmp_path / "1CRN.pdb").write_text("")
    s = FakeSession({"1CRN.pdb": Resp(200, PDB_TEXT)})
    r = fetch_structure("1CRN", session=s, cache_path=str(tmp_path))
    assert not r.from_cache and os.path.getsize(tmp_path / "1CRN.pdb") > 0


def test_alphafold_cif_url_fallback_when_pdb_url_missing(tmp_path):
    """Regression (QW-4): AlphaFold DB entries lacking pdbUrl fall back to cifUrl and cache as .cif."""
    cif_text = "data_AF_P99999\n_entry.id AF_P99999\n"
    s = FakeSession({
        "api/prediction/P99999": Resp(200, payload=[{"cifUrl": "https://example.org/AF-P99999-F1-model_v4.cif"}]),
        "AF-P99999-F1-model_v4.cif": Resp(200, cif_text),
    })
    r1 = fetch_structure("P99999", session=s, cache_path=str(tmp_path))
    assert r1.is_alphafold is True
    assert r1.label == "AF-P99999"
    assert r1.filename == "AF-P99999.cif"
    assert r1.text == cif_text
    assert not r1.from_cache

    # Second call serves from .cif cache without extra network calls
    r2 = fetch_structure("P99999", session=s, cache_path=str(tmp_path))
    assert r2.from_cache is True
    assert r2.filename == "AF-P99999.cif"
    assert len(s.calls) == 2
