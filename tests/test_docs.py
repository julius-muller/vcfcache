"""The documentation site (docs/) stays in step with the command line.

1. Every option of every command appears on the generated CLI page (rerun
   scripts/gen_cli_reference.py after changing the parser).
2. Every `vcfcache <command> ...` line in a README or docs code block names an existing
   command and only options that command has.
3. Run the offline tutorial and README demo, including cached/direct comparison.
"""

import importlib.util
import os
import re
import shlex
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parent.parent
DOCS = ROOT / "docs"
SCRIPT = ROOT / "scripts" / "gen_cli_reference.py"
if not (DOCS / "reference" / "cli.md").exists() or not SCRIPT.exists():
    pytest.skip(
        "docs/ not in this checkout (e.g. the Docker test image)",
        allow_module_level=True,
    )

spec = importlib.util.spec_from_file_location(
    "gen_cli", ROOT / "scripts" / "gen_cli_reference.py"
)
gen_cli = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gen_cli)

OPTION = re.compile(r"(?<![\w-])(--?[A-Za-z][\w-]*)")


@pytest.fixture(scope="module")
def helps():
    """Return {command: help text} for every vcfcache command."""
    return {name: gen_cli.run_help(name) for name, _ in gen_cli.commands()}


def options(text):
    """Return the option strings named in a help text."""
    return set(OPTION.findall(text))


def test_cli_page_lists_every_option(helps):
    page = (DOCS / "reference" / "cli.md").read_text()
    for name, text in helps.items():
        assert (
            f"## `vcfcache {name}`" in page
        ), f"command {name} missing; rerun gen_cli_reference.py"
        section = page.split(f"## `vcfcache {name}`", 1)[1].split("\n## ", 1)[0]
        missing = options(text) - options(section)
        assert (
            not missing
        ), f"{name}: {sorted(missing)} missing; rerun gen_cli_reference.py"


def doc_commands():
    """Yield (page, command line) for every vcfcache call in a docs code block."""
    for page in [ROOT / "README.md", *sorted(DOCS.rglob("*.md"))]:
        if page.name == "cli.md":
            continue
        blocks = re.findall(r"```[^\n]*\n(.*?)```", page.read_text(), flags=re.S)
        for block in blocks:
            for line in block.replace("\\\n", " ").splitlines():
                for m in re.finditer(r"(?:^|[\s;&|(])vcfcache\s+(\S.*)", line):
                    call = re.split(r"\s(?:\||&&|;|#)\s?", m.group(1))[0]
                    yield page.relative_to(ROOT), "vcfcache " + call


def test_doc_commands_exist(helps):
    calls = list(doc_commands())
    assert len(calls) > 20
    for page, call in calls:
        words = shlex.split(call, comments=True)
        if len(words) < 2 or words[1] in ("-h", "--help", "-v", "--version"):
            continue  # "pip install vcfcache", "vcfcache --help"
        assert words[1] in helps, f"{page}: unknown command in `{call}`"
        known = options(helps[words[1]])
        for w in words[2:]:
            flag = w.split("=", 1)[0]
            if flag.startswith("-") and flag != "-":
                assert (
                    flag in known
                ), f"{page}: `{call}` uses {flag}, unknown to {words[1]}"


def test_readme_demo(tmp_path):
    assert "vcfcache demo\n" in (ROOT / "README.md").read_text()
    result = subprocess.run(
        [sys.executable, "-m", "vcfcache", "demo"],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0, result.stderr + result.stdout
    assert "SUCCESS: Cached and uncached outputs are identical!" in result.stdout


@pytest.mark.parametrize(
    "tag,expected",
    [("CLNVAR", ("benign", "pathogenic")), ("RS", ("9876543", "8765432"))],
)
def test_tutorial(tmp_path, tag, expected):
    """Execute the actual tutorial blocks, offline, using the installed package."""
    page = (DOCS / "get-started/tutorial.md").read_text()
    # Also exercise a numeric INFO tag with the exact same reference and recipe.
    page = page.split("## Optional:")[0].replace("CLNVAR", tag)
    script = ["set -euo pipefail"]
    for language, name, body in re.findall(
        r'```(bash|yaml)(?: title="([\w.]+)")?\n(.*?)\n```', page, re.S
    ):
        if language == "bash":
            script.append(body)
        else:
            assert name in {"annotation.yaml", "params.yaml"}
            script.append(f"printf '%s\\n' {shlex.quote(body)} > {name}")
    env = dict(os.environ, PATH=f"{Path(sys.executable).parent}:{os.environ['PATH']}")
    result = subprocess.run(
        ["bash", "-c", "\n".join(script)],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0, result.stderr + result.stdout
    assert f"chr1\t5\t{expected[0]}\nchr1\t7\t{expected[1]}" in result.stdout
    run = tmp_path / "first-cache"
    assert (run / "cached.bcf.csi").is_file()
    assert (run / "cached.records").read_bytes() == (
        run / "direct.records"
    ).read_bytes()
    stats = yaml.safe_load(
        (run / "cached/sample_vcstats/compare_stats.yaml").read_text()
    )
    counts = stats["variant_counts"]
    assert counts["input_variants"] == counts["total_output"] == 7
    assert counts["missing_variants"] == 6
    # Piping a BCF must not mix in messages about default parameters. Exercise
    # real setup/cleanup, not just the no-statistics branch of annotate().
    streamed = subprocess.run(
        [
            sys.executable,
            "-m",
            "vcfcache",
            "annotate",
            "-a",
            "sites/cache/identifiers",
            "-i",
            "sample.bcf",
            "-o",
            "-",
            "--statistics",
            "none",
        ],
        cwd=run,
        env=dict(
            env, TMPDIR=str(tmp_path), EXAMPLE_REFERENCE=str(run / "reference.bcf")
        ),
        capture_output=True,
        check=True,
        timeout=30,
    )
    assert streamed.stdout.startswith(b"\x1f\x8b")
    assert (
        subprocess.check_output(["bcftools", "view", "-H", "-"], input=streamed.stdout)
        == (run / "direct.records").read_bytes()
    )
    assert not list(tmp_path.glob("vcfcache_stats_*"))
