"""The documentation site (docs/) stays in step with the command line.

1. Every option of every command appears on the generated CLI page (rerun
   scripts/gen_cli_reference.py after changing the parser).
2. Every `vcfcache <command> ...` line in a docs code block names an existing
   command and only options that command has.
"""

import importlib.util
import re
import shlex
from pathlib import Path

import pytest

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
        assert f"## `vcfcache {name}`" in page, (
            f"command {name} missing; rerun gen_cli_reference.py"
        )
        missing = options(text) - options(page)
        assert not missing, (
            f"{name}: {sorted(missing)} missing; rerun gen_cli_reference.py"
        )


def doc_commands():
    """Yield (page, command line) for every vcfcache call in a docs code block."""
    for page in sorted(DOCS.rglob("*.md")):
        if page.name == "cli.md":
            continue
        blocks = re.findall(r"```[^\n]*\n(.*?)```", page.read_text(), flags=re.S)
        for block in blocks:
            for line in block.replace("\\\n", " ").splitlines():
                for m in re.finditer(r"(?:^|[\s;&|(])vcfcache\s+(\S.*)", line):
                    call = re.split(r"\s(?:\||&&|;|#)\s?", m.group(1))[0]
                    yield page.relative_to(DOCS), "vcfcache " + call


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
                assert flag in known, (
                    f"{page}: `{call}` uses {flag}, unknown to {words[1]}"
                )
