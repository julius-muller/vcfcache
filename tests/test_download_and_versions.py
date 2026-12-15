"""Local-only regressions for shared Zenodo roots and pinned recipes."""

import shutil
import sys
import tarfile

import pytest
import yaml

from vcfcache import cli
from vcfcache.demo import get_demo_data_dir
from vcfcache.utils.validation import check_tool_version


def test_download_collisions(tmp_path, monkeypatch):
    base = tmp_path / "store"
    monkeypatch.setenv("VCFCACHE_DIR", str(base))
    source = tmp_path / "shared"
    (source / "blueprint").mkdir(parents=True)
    sites = source / "blueprint/vcfcache.bcf"
    sites.write_bytes(b"sites")

    def download(doi, path, sandbox):
        with tarfile.open(path, "w:gz") as archive:
            archive.add(source, arcname=source.name)

    monkeypatch.setattr(cli, "download_doi", download)

    def run(command="cache-build", *args):
        monkeypatch.setattr(
            sys, "argv", ["vcfcache", command, "--doi", "10.5281/zenodo.1", *args]
        )
        cli.main()

    run("blueprint-init")
    with pytest.raises(FileExistsError):
        run("blueprint-init")
    root = base / "caches/shared"
    for name in ("vep", "fastvep", "other"):
        recipe = source / "cache" / name
        recipe.mkdir(parents=True)
        (recipe / "annotation.yaml").write_text(name)
        (recipe / "vcfcache_annotated.bcf").write_bytes(b"annotated")
        if name == "other":
            sites.write_bytes(b"different")
            with pytest.raises(FileExistsError):
                run()
            assert not (root / "cache/other").exists()
        else:
            run()
            (recipe / "annotation.yaml").write_text("replacement")
            with pytest.raises(FileExistsError):
                run("cache-build", "-f")
            assert (root / "cache" / name / "annotation.yaml").read_text() == name
        shutil.rmtree(recipe)
    assert (root / "cache/vep/annotation.yaml").read_text() == "vep"
    assert (root / "blueprint/vcfcache.bcf").read_bytes() == b"sites"
    assert not list(base.glob(".vcfcache-*"))


@pytest.mark.parametrize(
    "command",
    [
        "echo 10.5.0",
        "echo 0.5.01",
        "echo 0.5.0-beta",
        "false",
        "true",
        "false | echo 0.5.0",
    ],
)
def test_failed_version_commands(command):
    with pytest.raises(ValueError):
        check_tool_version("0.5.0", command)


def test_version_failure_precedes_output_setup(tmp_path, monkeypatch):
    def run(*args):
        monkeypatch.setattr(sys, "argv", ["vcfcache", *map(str, args)])
        cli.main()

    data = get_demo_data_dir()
    root = tmp_path / "sites"
    run("blueprint-init", "-i", data / "demo_bp.bcf", "-o", root)
    recipe = tmp_path / "recipe.yaml"
    recipe.write_text(
        (data / "demo_annotation.yaml")
        .read_text()
        .replace('required_tool_version: ""', 'required_tool_version: "1.0"')
    )
    params = tmp_path / "params.yaml"
    settings = yaml.safe_load((data / "demo_params.yaml").read_text())
    settings["tool_version_command"] = "echo 1.0"
    params.write_text(yaml.safe_dump(settings))
    build = ["cache-build", "-d", root, "-n", "demo", "-a", recipe, "-y", params]
    run(*build)
    cache = root / "cache/demo"
    settings["tool_version_command"] = "echo 1.1"
    params.write_text(yaml.safe_dump(settings))
    with pytest.raises(ValueError, match="version mismatch"):
        run(*build, "-f")
    assert (cache / "vcfcache_annotated.bcf").is_file()
    for mode in ([], ["--uncached"]):
        with pytest.raises(ValueError, match="version mismatch"):
            run(
                "annotate",
                "-i",
                data / "demo_sample.vcf.gz",
                "-a",
                cache,
                "-y",
                params,
                "-o",
                tmp_path / "out.bcf",
                "--stats-dir",
                tmp_path / "stats",
                *mode,
            )
    assert not (tmp_path / "stats").exists()
    assert not (tmp_path / "out.bcf").exists()


def test_requirements(monkeypatch, tmp_path, capsys):
    for suffix in (".bcf", ".bcf.csi"):
        shutil.copyfile(
            get_demo_data_dir() / ("demo_bp" + suffix),
            tmp_path / ("vcfcache_annotated" + suffix),
        )
    recipe = tmp_path / "annotation.yaml"
    recipe.write_text(
        'annotation_cmd: echo ok\nrequired_tool_version: "0.5.0"\ngenome_build: GRCh38\n'
    )
    params = tmp_path / "params.snapshot.yaml"
    sentinel = tmp_path / "ran"
    params.write_text(yaml.safe_dump({"tool_version_command": f"touch {sentinel}"}))
    cli._print_annotation_command(tmp_path)
    assert not sentinel.exists()
    assert "not checked" in capsys.readouterr().out
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "vcfcache",
            "annotate",
            "--requirements",
            "-a",
            str(tmp_path),
            "-y",
            str(params),
        ],
    )
    for version in ("0.5.1", "0.5.0"):
        params.write_text(
            yaml.safe_dump(
                {
                    **yaml.safe_load(
                        (get_demo_data_dir() / "demo_params.yaml").read_text()
                    ),
                    "tool_version_command": f"echo fastvep {version}",
                }
            )
        )
        if version == "0.5.1":
            with pytest.raises(ValueError, match="version mismatch"):
                cli.main()
        else:
            cli.main()
            assert "0.5.0 (matched)" in capsys.readouterr().out
