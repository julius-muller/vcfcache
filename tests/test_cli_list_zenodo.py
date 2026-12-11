import sys

import vcfcache.cli as cli


def test_cli_list_queries_zenodo(monkeypatch, capsys):
    monkeypatch.setattr(
        cli,
        "search_zenodo_records",
        lambda item_type, genome=None, source=None, sandbox=False, min_size_mb=1.0: [
            {"title": "VCFcache cache: x", "doi": "10.5281/zenodo.fake", "created": "2025-01-01", "size_mb": 0.01}
        ],
    )

    args = ["list", "caches"]
    monkeypatch.setattr(cli, "sys", sys)
    monkeypatch.setattr(sys, "argv", ["vcfcache"] + args)
    cli.main()
    captured = capsys.readouterr()
    assert "Available vcfcache caches on Zenodo" in captured.out
    assert "10.5281/zenodo.fake" in captured.out
