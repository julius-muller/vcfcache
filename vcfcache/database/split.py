"""Portable split annotation. Only bcftools runs here, never a recipe command."""

import hashlib
import json
import os
import re
import subprocess
import tempfile
import time
from pathlib import Path

import pysam

from vcfcache import __version__
from vcfcache.database import preserving as engine
from vcfcache.utils.schemas import validate_annotation_yaml

SCHEMA = 1
FORMATS = {"vcf.gz": ("-Oz", ".tbi"), "bcf": ("-Ob", ".csi"), "vcf": ("-Ov", "")}


def _digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _write(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")


def _header(path):
    with pysam.VariantFile(str(path)) as variants:
        return {
            key: [str(value.number), value.type, str(value.record).strip()]
            for key, value in variants.header.info.items()
        }


def _compatible(expected, actual, *, required):
    for key, fields in expected.items():
        if key not in actual:
            if required:
                raise ValueError(f"Missing annotation header INFO/{key}")
            continue
        if fields[:2] != actual[key][:2] or (key == "CSQ" and fields != actual[key]):
            raise ValueError(
                f"Incompatible INFO/{key} header; use the cache recipe and field order"
            )


def _identity(tool, path):
    samples, digest = engine.identity(tool, path, ordered=True)
    return hashlib.sha256(samples + digest.encode()).hexdigest()


def _convert(tool, source, target, fmt, threads, remove=()):
    mode, suffix = FORMATS[fmt]
    cmd = [
        tool,
        "view",
        "--no-version",
        "--threads",
        str(threads),
        mode,
        "-o",
        str(target),
    ]
    if remove:
        # The overlay adds cache declarations even on misses. Do not feed
        # empty CSQ/plugin definitions to VEP; it must declare its own schema.
        cmd[1] = "annotate"
        cmd.extend(["-x", ",".join("INFO/" + tag for tag in remove)])
    if suffix:
        cmd.append("--write-index=" + suffix[1:])
    subprocess.run([*cmd, str(source)], check=True)


def _files(kind):
    """Fixed names only: never interpret paths or shell fragments from state."""
    yield "regions.bed"
    files = ["hits"]
    if kind == "exposed":
        yield "exposed.tsv"
        files += ["rest", "own", "cached"]
    elif kind == "shared":
        files.append("near")
    elif kind != "plain":
        raise ValueError("Invalid lookup shard")
    for name in files:
        yield name + ".bcf"
        yield name + ".bcf.csi"


def _bundle_paths(root, fmt, kinds):
    misses = "misses." + fmt
    yield root / misses
    suffix = FORMATS[fmt][1]
    if suffix:
        yield root / (misses + suffix)
    for i, kind in enumerate(kinds):
        for name in _files(kind):
            yield root / "state" / f"shard-{i}" / name


def _checksums(root, fmt, kinds):
    result = {}
    for path in _bundle_paths(root, fmt, kinds):
        if not path.resolve().is_relative_to(root) or not path.is_file():
            raise ValueError(f"Invalid or missing lookup file: {path.name}")
        result[str(path.relative_to(root))] = _digest(path)
    return result


def lookup(directory, source, output, fmt, threads, tool, logger):
    """Publish a self-contained snapshot of completed lookup shards."""
    start = time.monotonic()
    directory, source, output = (
        directory.absolute(),
        source.absolute(),
        output.absolute(),
    )
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Use a new lookup directory: {output}")
    recipe = directory / "annotation.yaml"
    cache = directory / "vcfcache_annotated.bcf"
    valid, message, config = validate_annotation_yaml(recipe)
    if not valid:
        raise ValueError(message)
    tag = config["must_contain_info_tag"]
    if not re.fullmatch(r"[A-Za-z_][\w.]*|1000G", tag):
        raise ValueError("Invalid recipe INFO tag")
    total = engine.count(tool, source)
    expected, original = _header(cache), _header(source)
    if tag not in expected:
        raise ValueError(f"Cache lacks INFO/{tag}")
    _compatible(expected, original, required=False)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        work = Path(tmp)
        layout, stats = engine.partition(
            tool, threads, work, source, cache, total, tag, logger
        )
        root = work / "bundle"
        root.mkdir()
        kinds = []
        for i, folder in enumerate(layout.folders):
            kind = (
                "exposed"
                if layout.exposed[i]
                else "shared" if layout.shared[i] else "plain"
            )
            kinds.append(kind)
            dest = root / "state" / folder.name
            dest.mkdir(parents=True)
            # Empty inputs do not have a range selection.
            (folder / "regions.bed").touch(exist_ok=True)
            for name in _files(kind):
                (folder / name).rename(dest / name)

        misses = work / "misses.bcf"
        _convert(
            tool,
            misses,
            root / ("misses." + fmt),
            fmt,
            threads,
            _header(misses).keys() - original.keys(),
        )
        missing = layout.missing
        manifest = {
            "schema": SCHEMA,
            "vcfcache": __version__,
            "format": fmt,
            "genome_build": config["genome_build"],
            "required_tool_version": config["required_tool_version"],
            "recipe_sha256": _digest(recipe),
            "tag": tag,
            "info": expected,
            "input_info": original,
            "shards": kinds,
            "miss_identity": _identity(tool, misses),
            "input_variants": total,
            "missing_variants": missing,
            "files": _checksums(root, fmt, kinds),
        }
        _write(root / "manifest.json", manifest)
        stats.update(
            input_variants=total,
            missing_variants=missing,
            hits=total - missing,
            hit_rate=(total - missing) / total if total else None,
            lookup_seconds=time.monotonic() - start,
        )
        _write(root / "statistics.json", stats)
        root.rename(output)
    logger.info(f"{total-missing} hits, {missing} misses: {output}")


def _restore(root, work, manifest):
    kinds = manifest["shards"]
    fmt = manifest["format"]
    if (
        not kinds
        or fmt not in FORMATS
        or manifest["files"] != _checksums(root, fmt, kinds)
    ):
        raise ValueError("Lookup integrity check failed")
    folders = []
    for i, kind in enumerate(kinds):
        folder = work / f"shard-{i}"
        folder.mkdir()
        folders.append(folder)
        for name in _files(kind):
            source = root / "state" / folder.name / name
            if name != "regions.bed" or source.stat().st_size:
                (folder / name).symlink_to(source)
    return engine.Shards(
        folders,
        [k == "exposed" for k in kinds],
        [k == "shared" for k in kinds],
        manifest["missing_variants"],
    )


def merge(directory, source, output, version, threads, tool, logger):
    """Validate external results in scratch and publish an indexed sample last."""
    start = time.monotonic()
    root = directory.resolve(strict=True)
    manifest = json.loads((root / "manifest.json").read_text())
    if manifest.get("schema") != SCHEMA:
        raise ValueError("Unsupported lookup schema; run lookup again")
    pin = manifest["required_tool_version"]
    if version is not None and pin and version != pin:
        raise ValueError(
            f"Annotation tool version mismatch: expected {pin}, got {version}"
        )
    if source is None and manifest["missing_variants"]:
        raise ValueError("Annotated misses required: supply -i")
    fmt = "bcf" if output.name.endswith(".bcf") else "vcf.gz"
    if not output.name.endswith("." + fmt):
        raise ValueError("Output must end in .bcf or .vcf.gz")
    target = output.absolute()
    index = FORMATS[fmt][1]
    if target.resolve().is_relative_to(root):
        raise ValueError("Output cannot be inside lookup")
    for suffix in ("", ".csi", ".tbi", ".statistics.json"):
        if os.path.lexists(str(target) + suffix):
            raise FileExistsError(f"Output already exists: {target}{suffix}")
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        work = Path(tmp)
        layout = _restore(root, work, manifest)
        if source is not None:
            annotated = work / "recipe.bcf"
            _convert(tool, source.absolute(), annotated, "bcf", threads)
            actual = engine.count(tool, annotated)
            if actual != layout.missing:
                raise ValueError(
                    f"Annotation record count changed: expected {layout.missing}, received {actual}"
                )
            if _identity(tool, annotated) != manifest["miss_identity"]:
                raise ValueError(
                    "Annotation changed identity, order, samples or FORMAT"
                )
            declarations = _header(annotated)
            _compatible(manifest["info"], declarations, required=True)
            _compatible(manifest["input_info"], declarations, required=True)
            unexpected = (
                declarations.keys()
                - manifest["info"].keys()
                - manifest["input_info"].keys()
            )
            if unexpected:
                raise ValueError(
                    f"Unexpected INFO declarations outside cache recipe: {sorted(unexpected)}"
                )

        staged = work / "output.bcf"
        engine.merge_shards(layout, tool, threads, work, staged, logger)
        if fmt != "bcf":
            _convert(tool, staged, work / "output.vcf.gz", fmt, threads)
            staged = work / "output.vcf.gz"
        total = manifest["input_variants"]
        if engine.count(tool, staged) != total:
            raise ValueError("Final output record count differs from input")
        _compatible(manifest["info"], _header(staged), required=True)
        stats = {
            "input_variants": total,
            "output_variants": total,
            "missing_variants": layout.missing,
            "hits": total - layout.missing,
            "hit_rate": (total - layout.missing) / total if total else None,
            "recipe_sha256": manifest["recipe_sha256"],
            "required_tool_version": pin,
            "reported_tool_version": version,
            "merge_seconds": time.monotonic() - start,
        }
        _write(work / "statistics.json", stats)
        # Hard links on the destination filesystem provide no-clobber publication.
        published = []
        try:
            for path, suffix in [
                (Path(str(staged) + index), index),
                (work / "statistics.json", ".statistics.json"),
                (staged, ""),
            ]:
                dest = Path(str(target) + suffix)
                os.link(path, dest)
                published.append(dest)
        except BaseException:
            for path in published:
                path.unlink()
            raise
    logger.info(f"Restored {total} records: {target}")
