"""Internationalization (i18n) completeness and consistency tests."""
from __future__ import annotations

import string

from yoda_ui.i18n import DEFAULT_LANGUAGE, SUPPORTED_LANGUAGES, TRANSLATIONS, translate


def _format_fields(text: str) -> set[str]:
    formatter = string.Formatter()
    return {
        field_name
        for _, field_name, _, _ in formatter.parse(text)
        if field_name is not None
    }


def test_supported_languages_match_translations():
    assert DEFAULT_LANGUAGE == "en"
    assert set(SUPPORTED_LANGUAGES.keys()) == set(TRANSLATIONS.keys())
    assert {"en", "tr"}.issubset(TRANSLATIONS.keys())


def test_all_locales_have_exact_key_parity():
    base_keys = set(TRANSLATIONS["en"].keys())
    for lang, table in TRANSLATIONS.items():
        keys = set(table.keys())
        assert keys == base_keys, (
            f"Locale {lang!r} key mismatch: "
            f"missing={sorted(base_keys - keys)}, extra={sorted(keys - base_keys)}"
        )


def test_all_locales_match_types_list_lengths_and_placeholders():
    en_table = TRANSLATIONS["en"]
    for lang, table in TRANSLATIONS.items():
        if lang == "en":
            continue
        for key, en_val in en_table.items():
            loc_val = table[key]
            assert type(loc_val) is type(en_val), (
                f"Type mismatch for {lang}.{key}: {type(loc_val)} != {type(en_val)}"
            )
            if isinstance(en_val, list):
                assert len(loc_val) == len(en_val), (
                    f"List length mismatch for {lang}.{key}: {len(loc_val)} != {len(en_val)}"
                )
            elif isinstance(en_val, str):
                assert loc_val.strip(), f"Empty string for {lang}.{key}"
                assert _format_fields(loc_val) == _format_fields(en_val), (
                    f"Placeholder mismatch for {lang}.{key}: "
                    f"{_format_fields(loc_val)} != {_format_fields(en_val)}"
                )


def test_translate_fallback_and_formatting():
    assert translate("en", "app_title") == "Yoda Studio"
    assert translate("tr", "app_title") == "Yoda Studio"
    assert translate("xx", "app_title") == "Yoda Studio"
    assert translate("en", "nonexistent_key_xyz") == "nonexistent_key_xyz"
    assert "42" in translate("en", "cmd_log_success", count=42)
    assert "42" in translate("tr", "cmd_log_success", count=42)
