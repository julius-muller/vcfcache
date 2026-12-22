"""Split jobs never have to execute, or even install, the external recipe."""

import json
import logging
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from tests.test_input_preserving import HEADER, ROWS, bcf, manager, records
from vcfcache.database import preserving, split

LOG = logging.getLogger(__name__)
CSQ = HEADER.replace("MOCK_ANNO", "CSQ").replace(
    "Test annotation", "Format: Allele|Gene"
)
RAW = "".join(line for line in CSQ.splitlines(True) if not line.startswith("##INFO"))


def cache(tmp_path, rows, header=HEADER, tag="MOCK_ANNO"):
    directory = tmp_path / "cache"
    directory.mkdir()
    bcf(directory, "vcfcache_annotated", rows, header)
    (directory / "annotation.yaml").write_text(
        yaml.safe_dump(
            dict(
                annotation_cmd="exit 99",
                required_tool_version="110",
                must_contain_info_tag=tag,
                genome_build="GRCh37",
            )
        )
    )
    (directory / "params.snapshot.yaml").write_text('tool_version_command: "exit 99"\n')
    return directory


def lookup(directory, source, fmt="vcf.gz"):
    root = directory.parent / "lookup"
    split.lookup(directory, source, root, fmt, 2, "bcftools", LOG)
    return root


def merge(root, source=None, suffix="bcf", version="110"):
    target = root.parent / ("out." + suffix)
    split.merge(root, source, target, version, 2, "bcftools", LOG)
    return target


@pytest.mark.parametrize("standalone", [False, True])
@pytest.mark.parametrize("partial", [False, True])
def test_contig_mismatch_before_routing(tmp_path, caplog, standalone, partial):
    # Both headers declare chr2, but only the partial case has a record there.
    header = HEADER.replace(
        "##contig=<ID=chr1,length=1000>",
        "##contig=<ID=chr1,length=1000>\n##contig=<ID=chr2,length=1000>",
    )
    first = ROWS[0]
    second = first.replace("chr1", "chr2")
    directory = cache(
        tmp_path,
        [r.replace("\t.\tGT:", "\tMOCK_ANNO=test\tGT:") for r in (first, second)],
        header,
    )
    bare = first.replace("chr1", "1")
    source = bcf(
        tmp_path,
        "sample",
        [bare, second] if partial else [bare],
        header.replace("chr1", "1"),
    )
    original = source.read_bytes()
    run = manager(tmp_path / "standalone", source)

    def route():
        if standalone:
            run.run("annotate", db_bcf=directory / "vcfcache_annotated.bcf")
            return run.last_run_stats
        return json.loads((lookup(directory, source) / "statistics.json").read_text())

    if not partial:
        with pytest.raises(
            RuntimeError, match="No contigs in common.*1 vs chr1.*rename-chrs"
        ):
            route()
        assert not run.output_file.exists()
        assert not (tmp_path / "lookup").exists()
    else:
        stats = route()
        assert stats["missing_variants"] == 1
        assert "1 vs chr1" in stats["contig_warning"]
        assert stats["contig_warning"] in caplog.text
        if standalone:
            direct = manager(tmp_path / "direct", source)
            direct.run("annotate-nocache")
            assert records(run.output_file) == records(direct.output_file)
        else:
            assert records(tmp_path / "lookup/misses.vcf.gz") == (bare + "\n").encode()
    assert source.read_bytes() == original


@pytest.mark.parametrize(
    "sample,cache_name", [("chr1", "1"), ("1", "chr1"), ("chrM", "MT"), ("MT", "chrM")]
)
def test_contig_aliases_are_diagnostic_only(sample, cache_name):
    with pytest.raises(RuntimeError, match=f"{sample} vs {cache_name}"):
        preserving.check_contig_overlap({sample}, {cache_name}, LOG)
    warning = preserving.check_contig_overlap({sample, "X"}, {cache_name, "X"}, LOG)
    assert f"{sample} vs {cache_name}" in warning


def test_unrelated_contigs_are_not_reported_as_naming_mismatches(caplog):
    with caplog.at_level(logging.INFO):
        assert (
            preserving.check_contig_overlap({"1", "2", "3"}, {"2", "3", "4"}, LOG)
            is None
        )
    assert "overlap=2" in caplog.text
    assert "Overlapping contigs" in caplog.text
    assert "mismatch" not in caplog.text
    with pytest.raises(RuntimeError, match="No contigs in common") as error:
        preserving.check_contig_overlap({"scaffold_1"}, {"chr1"}, LOG)
    assert "rename-chrs" not in str(error.value)


@pytest.mark.parametrize("fmt", ["vcf.gz", "bcf", "vcf"])
def test_split_matches_standalone(tmp_path, monkeypatch, fmt):
    monkeypatch.setattr(preserving, "MIN_SHARD", 1)
    monkeypatch.setattr(preserving, "WINDOW_RATIO", 0)
    monkeypatch.setattr(preserving, "SAMPLE", 1)
    rows = [ROWS[0].replace("\tC\t", "\tT\t"), *ROWS]
    source = bcf(tmp_path, "sample", rows)
    directory = cache(
        tmp_path, [ROWS[i].replace("\t.\tGT:", "\tMOCK_ANNO=test\tGT:") for i in [0, 5]]
    )
    standalone = manager(tmp_path / "standalone", source)
    standalone.run("annotate", db_bcf=directory / "vcfcache_annotated.bcf")
    root = lookup(directory, source, fmt)
    manifest = json.loads((root / "manifest.json").read_text())
    assert manifest["shards"].count("exposed") >= 1
    assert len(manifest["shards"]) == 2
    assert str(tmp_path) not in str(manifest)
    assert manifest["missing_variants"] == len(rows) - 1
    misses = root / ("misses." + fmt)
    if fmt == "vcf":
        misses = bcf(tmp_path, "copy", records(misses).decode().splitlines())
    else:
        assert Path(str(misses) + (".tbi" if fmt == "vcf.gz" else ".csi")).exists()
    external = manager(tmp_path / "external", misses)
    external.run("annotate-nocache")
    source.unlink()
    shutil.rmtree(directory)
    relocated = root.rename(tmp_path / "relocated lookup")
    for item in relocated.rglob("*"):
        item.chmod(0o555 if item.is_dir() else 0o444)
    try:
        for suffix in ["bcf", "vcf.gz"]:
            target = merge(relocated, external.output_file, suffix)
            assert records(target) == records(standalone.output_file)
            assert preserving.count("bcftools", target) == len(rows)
    finally:
        for item in relocated.rglob("*"):
            if item.is_dir():
                item.chmod(0o755)


@pytest.mark.parametrize(
    "rows", [[], [ROWS[0]], [ROWS[0], ROWS[0].replace("\tC\t", "\tT\t")]]
)
def test_zero_misses(tmp_path, rows):
    directory = cache(
        tmp_path, [r.replace("\t.\tGT:", "\tCSQ=test\tGT:") for r in rows], CSQ, "CSQ"
    )
    root = lookup(directory, bcf(tmp_path, "sample", rows, RAW))
    out = merge(root, suffix="vcf.gz")
    assert preserving.count("bcftools", out) == len(rows)
    assert (
        split._header(out)["CSQ"]
        == split._header(directory / "vcfcache_annotated.bcf")["CSQ"]
    )
    assert records(out).count(b"CSQ=test") == len(rows)


def test_wrong_external_results_and_state(tmp_path):
    directory = cache(tmp_path, [], CSQ, "CSQ")
    rows = [ROWS[0], ROWS[0].replace("\tC\t", "\tT\t")]
    root = lookup(directory, bcf(tmp_path, "sample", rows, RAW))
    assert "CSQ" not in split._header(root / "misses.vcf.gz")
    with pytest.raises(ValueError, match="required"):
        merge(root)
    with pytest.raises(ValueError, match="version mismatch"):
        merge(root, version="111")
    for error, contents, header in [
        ("INFO/CSQ", rows, RAW),
        ("INFO/CSQ", rows, CSQ.replace("Allele|Gene", "Gene|Allele")),
        ("count", rows[:1], CSQ),
        ("identity", rows[::-1], CSQ),
        ("identity", rows, CSQ.replace("SAMPLE", "OTHER")),
        ("identity", [rows[0], rows[1].replace("0/1", "1/1")], CSQ),
    ]:
        bcf(tmp_path, "external", contents, header)
        with pytest.raises(ValueError, match=error):
            merge(root, tmp_path / "external.vcf")
        assert not list(tmp_path.glob("out.*"))
    (root / "state/shard-0/hits.bcf").write_bytes(b"corrupt")
    with pytest.raises(ValueError, match="integrity"):
        merge(root, tmp_path / "external.vcf")
    assert not list(tmp_path.glob("out.*"))


def split_cli(*args):
    subprocess.run([sys.executable, "-m", "vcfcache.cli", *args], check=True)


def test_merge_frozen_070_lookup(tmp_path):
    """Read an actual schema-1 handoff from 0.7.0; never regenerate it in tests."""
    bundle = Path(__file__).parent / "data" / "lookup-v0.7.0"
    annotated = tmp_path / "external.vcf"
    annotated.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Gene">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "1\t20\t.\tT\tC\t60\tPASS\tCSQ=C|MISS\tGT\t1/1\n"
    )
    out = tmp_path / "sample.vcf.gz"
    split_cli(
        "merge",
        "--lookup",
        bundle,
        "--input",
        annotated,
        "--output",
        out,
        "--threads",
        "2",
        "--tool-version",
        "110.1",
        "--quiet",
    )
    assert Path(str(out) + ".tbi").is_file()
    assert records(out).splitlines() == [
        b"1\t10\t.\tA\tG\t50\tPASS\tCSQ=G|HIT\tGT\t0/1",
        b"1\t20\t.\tT\tC\t60\tPASS\tCSQ=C|MISS\tGT\t1/1",
    ]
    info = json.loads(Path(str(out) + ".statistics.json").read_text())
    assert info["hits"] == info["missing_variants"] == 1
    assert info["hit_rate"] == 0.5
    assert info["input_variants"] == info["output_variants"] == 2
    assert info["reported_tool_version"] == info["required_tool_version"] == "110.1"
    assert info["merge_seconds"] >= 0


def test_07_cli_lookup_and_bypass(tmp_path):
    row = ROWS[0]
    directory = cache(
        tmp_path, [row.replace("\t.\tGT:", "\tCSQ=test\tGT:")], CSQ, "CSQ"
    )
    sample = bcf(tmp_path, "sample", [row], RAW)
    bundle = tmp_path / "handoff"
    split_cli(
        "lookup",
        "--cache",
        directory,
        "--input",
        sample,
        "--output",
        bundle,
        "--threads",
        "2",
        "-q",
    )
    manifest = json.loads((bundle / "manifest.json").read_text())
    assert manifest["schema"] == 1
    assert manifest["format"] == "vcf.gz"
    assert manifest["missing_variants"] == 0
    assert manifest["input_variants"] == 1
    assert (bundle / "state").is_dir()
    assert (bundle / "misses.vcf.gz.tbi").is_file()
    assert preserving.count("bcftools", bundle / "misses.vcf.gz") == 0
    stats = json.loads((bundle / "statistics.json").read_text())
    assert stats["hits"] == stats["input_variants"] == 1
    assert stats["missing_variants"] == 0 and stats["hit_rate"] == 1
    assert stats["lookup_seconds"] >= 0
    out = tmp_path / "complete.bcf"
    split_cli("merge", "-d", bundle, "-o", out, "-q")
    assert Path(str(out) + ".csi").is_file()
    assert b"CSQ=test" in records(out)

    manifest["schema"] = 999
    (bundle / "manifest.json").write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="Unsupported lookup schema"):
        merge(bundle)
    assert not (tmp_path / "out.bcf").exists()
