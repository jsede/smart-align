"""Unit tests for Smart-Align v0.2.0 version bump, manifest metadata, and CLI flags."""
from __future__ import annotations

import importlib.metadata
import io
import json
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

import pytest

import smart_align
from smart_align.cli import build_parser
from smart_align.cli import main as cli_main
from smart_align.io import _get_smart_align_version, write_manifest_json


def test_package_version_is_0_2_0() -> None:
    assert smart_align.__version__ == "0.2.0"
    assert _get_smart_align_version() == "0.2.0"
    assert importlib.metadata.version("smart-align") == "0.2.0"


def test_get_smart_align_version_prefers_loaded_dunder_version(monkeypatch: pytest.MonkeyPatch) -> None:
    def _stale_meta(_name: str) -> str:
        return "0.1.0"

    monkeypatch.setattr(importlib.metadata, "version", _stale_meta)
    assert _get_smart_align_version() == "0.2.0"


def test_manifest_records_smart_align_version_0_2_0(tmp_path: Path) -> None:
    man_path = tmp_path / "manifest.json"
    payload = write_manifest_json(man_path, mafft_bin="/nonexistent/mafft_xyz")
    assert payload["smart_align_version"] == "0.2.0"
    loaded = json.loads(man_path.read_text(encoding="utf-8"))
    assert loaded["smart_align_version"] == "0.2.0"


def test_cli_version_and_v020_help_flags() -> None:
    out_buf = io.StringIO()
    err_buf = io.StringIO()
    with redirect_stdout(out_buf), redirect_stderr(err_buf):
        with pytest.raises(SystemExit) as exc_ver:
            cli_main(["--version"])
    assert exc_ver.value.code == 0
    assert "smart-align 0.2.0" in (out_buf.getvalue() + err_buf.getvalue())

    help_buf = io.StringIO()
    with redirect_stdout(help_buf):
        with pytest.raises(SystemExit) as exc_help:
            cli_main(["--help"])
    assert exc_help.value.code == 0
    help_txt = help_buf.getvalue()
    assert "--profile" in help_txt
    assert "--include-defective-per-gene" in help_txt


def test_cli_parser_defaults_and_flags_for_profile_and_defective_per_gene() -> None:
    parser = build_parser()
    ns_default = parser.parse_args(["in.gb", "-o", "out"])
    assert ns_default.profile is False
    assert ns_default.include_defective_per_gene is False

    ns_enabled = parser.parse_args(
        ["in.gb", "-o", "out", "--profile", "--include-defective-per-gene"]
    )
    assert ns_enabled.profile is True
    assert ns_enabled.include_defective_per_gene is True
