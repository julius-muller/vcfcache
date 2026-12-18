"""Write docs/reference/cli.md from the help text of every vcfcache command.

Usage: python scripts/gen_cli_reference.py   (run after changing a command or option)
tests/test_docs.py checks that every option of the parser appears on the page.
"""

import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "docs" / "reference" / "cli.md"

PROG = "import sys; sys.argv[0] = 'vcfcache'; from vcfcache.cli import main; main()"

INTRO = """# Command line

!!! abstract "In short"
    `annotate` is the everyday command. `cache-build --doi` downloads a published cache;
    `blueprint-init`, `blueprint-extend` and `cache-build -d` build your own. `list`, `push`, `compare`
    and `demo` help around them. Use [`lookup` and `merge`](../guides/nextflow.md)
    for an external annotation task. Both accept `-q` for quieter logs.

This page is generated from `vcfcache <command> --help` by `scripts/gen_cli_reference.py`.

| Command | Purpose |
|---|---|
"""


def run_help(*args):
    """Return the help text of `vcfcache <args> --help` at a fixed width."""
    env = dict(os.environ, COLUMNS="100", NO_COLOR="1")
    out = subprocess.run(
        [sys.executable, "-c", PROG, *args, "--help"],
        capture_output=True,
        text=True,
        env=env,
        check=True,
        cwd=ROOT,
    )
    return out.stdout.rstrip()


def commands():
    """Return [(name, one-line purpose)] from the top-level help, in its order."""
    text = run_help().split("Available commands:", 1)[1]
    cmds = []
    for line in text.splitlines():
        m = re.match(r"\s{4}(\S+)\s{2,}(.*)", line)
        if m:
            cmds.append([m.group(1), m.group(2).strip()])
        elif cmds and re.match(r"\s{10,}\S", line):
            cmds[-1][1] += " " + line.strip()
    return [tuple(c) for c in cmds]


def main():
    """Write the page."""
    cmds = commands()
    parts = [INTRO]
    parts += [f"| [`{n}`](#vcfcache-{n}) | {p} |\n" for n, p in cmds]
    for n, _ in cmds:
        parts.append(f"\n## `vcfcache {n}`\n\n```text\n{run_help(n)}\n```\n")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("".join(parts))
    print(OUT)


if __name__ == "__main__":
    main()
