#!/usr/bin/env python3
"""Verify that public Python API signatures stay in sync with skill and docs.

Compares live PyO3 signatures from `precellar` against the documented signatures
and parameter tables in:
  - skills/precellar-usage/references/api.md
  - docs/alignment_pipeline.md

Exits non-zero if any documented signature or parameter table drifts from the
compiled Python API. Does not modify any documentation files.
"""

from __future__ import annotations

import ast
import inspect
import re
import sys
from pathlib import Path
from typing import Any

import precellar

REPO_ROOT = Path(__file__).resolve().parents[1]
API_MD = REPO_ROOT / "skills/precellar-usage/references/api.md"
PIPELINE_MD = REPO_ROOT / "docs/alignment_pipeline.md"

_NO_DEFAULT = object()


def _runtime_params(obj: Any) -> list[tuple[str, bool, bool, Any]]:
    """Return [(name, kw_only, has_default, default_or_sentinel), ...] from inspect."""
    sig = inspect.signature(obj)
    out = []
    for i, param in enumerate(sig.parameters.values()):
        if i == 0 and param.name == "self":
            continue
        kw_only = param.kind == inspect.Parameter.KEYWORD_ONLY
        if param.default is inspect.Parameter.empty:
            out.append((param.name, kw_only, False, _NO_DEFAULT))
        else:
            out.append((param.name, kw_only, True, param.default))
    return out


def _eval_default(node: ast.expr) -> Any:
    try:
        return ast.literal_eval(node)
    except Exception:
        return Ellipsis


def _parse_doc_signature(sig_text: str) -> list[tuple[str, bool, bool, Any]]:
    """Parse a Python parameter list like '(a, *, b=1)' using stdlib ast."""
    cleaned = sig_text.strip()
    if not (cleaned.startswith("(") and cleaned.endswith(")")):
        raise ValueError(f"expected parenthesized signature, got: {sig_text!r}")
    tree = ast.parse(f"def _f{cleaned}: pass")
    func = tree.body[0]
    assert isinstance(func, ast.FunctionDef)
    args = func.args
    pos_args = list(args.posonlyargs) + list(args.args)
    pos_defaults = [_NO_DEFAULT] * (len(pos_args) - len(args.defaults)) + [
        _eval_default(d) for d in args.defaults
    ]
    out = []
    for arg, default in zip(pos_args, pos_defaults):
        out.append((arg.arg, False, default is not _NO_DEFAULT, default))
    for arg, dnode in zip(args.kwonlyargs, args.kw_defaults):
        if dnode is None:
            out.append((arg.arg, True, False, _NO_DEFAULT))
        else:
            out.append((arg.arg, True, True, _eval_default(dnode)))
    return out


def _compare_signatures(
    doc_label: str,
    symbol: str,
    obj: Any,
    doc_sig_text: str,
    errors: list[str],
) -> list[str]:
    """Compare runtime signature of `obj` with `doc_sig_text`; return runtime param names."""
    runtime = _runtime_params(obj)
    runtime_names = [p[0] for p in runtime]
    try:
        documented = _parse_doc_signature(doc_sig_text)
    except Exception as exc:
        errors.append(f"[{doc_label}] {symbol}: failed to parse documented signature {doc_sig_text!r}: {exc}")
        return runtime_names

    doc_names = [p[0] for p in documented]
    if runtime_names != doc_names:
        missing = [n for n in runtime_names if n not in doc_names]
        extra = [n for n in doc_names if n not in runtime_names]
        parts = []
        if missing:
            parts.append(f"missing in docs: {missing}")
        if extra:
            parts.append(f"extra/unknown in docs: {extra}")
        if not parts:
            parts.append(f"parameter order differs (code={runtime_names}, docs={doc_names})")
        errors.append(f"[{doc_label}] {symbol}: signature drift — {'; '.join(parts)}")
        return runtime_names

    for (r_name, r_kw, r_has_def, r_def), (_, d_kw, d_has_def, d_def) in zip(runtime, documented):
        if r_kw != d_kw:
            errors.append(
                f"[{doc_label}] {symbol}.{r_name}: keyword-only mismatch "
                f"(code kw_only={r_kw}, docs kw_only={d_kw})"
            )
        if r_has_def != d_has_def:
            errors.append(
                f"[{doc_label}] {symbol}.{r_name}: default presence mismatch "
                f"(code has_default={r_has_def}, docs has_default={d_has_def})"
            )
        elif r_has_def and r_def is not Ellipsis and d_def is not Ellipsis:
            if r_def != d_def or type(r_def) is not type(d_def):
                errors.append(
                    f"[{doc_label}] {symbol}.{r_name}: default value mismatch "
                    f"(code={r_def!r}, docs={d_def!r})"
                )
    return runtime_names


def _extract_table_sig(text: str, key: str) -> str | None:
    """Find a markdown table row `| `key` | `(sig)` |` (or `key(sig)`) and return `(sig)`."""
    pattern = re.compile(
        rf"^\|\s*`{re.escape(key)}`\s*\|\s*`(?:{re.escape(key)})?(\([^`]*\))`",
        re.MULTILINE,
    )
    match = pattern.search(text)
    return match.group(1) if match else None


def _extract_param_table_names(section_text: str) -> list[str]:
    """Extract parameter names from a `| Parameter | Default | Description |` table."""
    m = re.search(r"^\|\s*Parameter\s*\|\s*Default\s*\|.*$", section_text, re.MULTILINE)
    if not m:
        return []
    names = []
    for line in section_text[m.end() :].splitlines()[1:]:
        stripped = line.strip()
        if not stripped.startswith("|"):
            if names:
                break
            continue
        if re.match(r"^\|\s*-+", stripped):
            continue
        cell = stripped.split("|")[1].strip()
        pm = re.match(r"^`([A-Za-z_][A-Za-z0-9_]*)`$", cell)
        if pm:
            names.append(pm.group(1))
    return names


def check_api_md(errors: list[str]) -> int:
    text = API_MD.read_text(encoding="utf-8")
    label = str(API_MD.relative_to(REPO_ROOT))
    checked = 0

    table_targets: list[tuple[str, str, Any]] = [
        ("validate", "Assay.validate", precellar.Assay.validate),
        ("update_region", "Assay.update_region", precellar.Assay.update_region),
        ("add_illumina_reads", "Assay.add_illumina_reads", precellar.Assay.add_illumina_reads),
        ("add_long_reads", "Assay.add_long_reads", precellar.Assay.add_long_reads),
        ("update_read", "Assay.update_read", precellar.Assay.update_read),
        ("modalities", "Assay.modalities", precellar.Assay.modalities),
        ("whitelist", "Assay.whitelist", precellar.Assay.whitelist),
        ("Star", "aligners.Star", precellar.aligners.Star),
        ("BwaMem2", "aligners.BwaMem2", precellar.aligners.BwaMem2),
        ("MiniBwa", "aligners.MiniBwa", precellar.aligners.MiniBwa),
        ("Minimap2", "aligners.Minimap2", precellar.aligners.Minimap2),
        ("NullSink", "sinks.NullSink", precellar.sinks.NullSink),
        ("BamSink", "sinks.BamSink", precellar.sinks.BamSink),
        ("FragmentsSink", "sinks.FragmentsSink", precellar.sinks.FragmentsSink),
        ("GeneQuantificationSink", "sinks.GeneQuantificationSink", precellar.sinks.GeneQuantificationSink),
        ("FastqPipeline", "FastqPipeline", precellar.FastqPipeline),
        (".with_barcode_correction", "FastqPipeline.with_barcode_correction", precellar.FastqPipeline.with_barcode_correction),
        (".with_sequencing_type", "FastqPipeline.with_sequencing_type", precellar.FastqPipeline.with_sequencing_type),
        (".with_max_reads", "FastqPipeline.with_max_reads", precellar.FastqPipeline.with_max_reads),
        (".preview", "FastqPipeline.preview", precellar.FastqPipeline.preview),
        (".with_middleware", "FastqPipeline.with_middleware", precellar.FastqPipeline.with_middleware),
        (".align_with", "FastqPipeline.align_with", precellar.FastqPipeline.align_with),
        ("AlignmentJob.run_sink", "AlignmentJob.run_sink", precellar.AlignmentJob.run_sink),
    ]

    for key, symbol, obj in table_targets:
        sig = _extract_table_sig(text, key)
        if sig is None:
            errors.append(f"[{label}] {symbol}: could not find signature row for `{key}`")
            continue
        _compare_signatures(label, symbol, obj, sig, errors)
        checked += 1

    # Bullet-list utilities with full signatures (excluding `...` abbreviated entries)
    for fn_name, obj in [
        ("inspect_fastq", precellar.utils.inspect_fastq),
        ("bam_to_fastq", precellar.utils.bam_to_fastq),
    ]:
        m = re.search(rf"^-\s*`{fn_name}(\([^`]*\))`", text, re.MULTILINE)
        if not m:
            errors.append(f"[{label}] utils.{fn_name}: could not find signature bullet")
            continue
        _compare_signatures(label, f"utils.{fn_name}", obj, m.group(1), errors)
        checked += 1

    return checked


def check_pipeline_md(errors: list[str]) -> int:
    text = PIPELINE_MD.read_text(encoding="utf-8")
    label = str(PIPELINE_MD.relative_to(REPO_ROOT))
    checked = 0

    table_targets: list[tuple[str, str, Any]] = [
        ("Assay(path)", "Assay", precellar.Assay),
        ("validate", "Assay.validate", precellar.Assay.validate),
        ("update_region", "Assay.update_region", precellar.Assay.update_region),
        ("add_illumina_reads", "Assay.add_illumina_reads", precellar.Assay.add_illumina_reads),
        ("add_long_reads", "Assay.add_long_reads", precellar.Assay.add_long_reads),
        ("update_read", "Assay.update_read", precellar.Assay.update_read),
        ("Star", "aligners.Star", precellar.aligners.Star),
        ("BwaMem2", "aligners.BwaMem2", precellar.aligners.BwaMem2),
        ("MiniBwa", "aligners.MiniBwa", precellar.aligners.MiniBwa),
        ("Minimap2", "aligners.Minimap2", precellar.aligners.Minimap2),
    ]
    for key, symbol, obj in table_targets:
        sig = _extract_table_sig(text, key)
        if sig is None:
            errors.append(f"[{label}] {symbol}: could not find signature row for `{key}`")
            continue
        _compare_signatures(label, symbol, obj, sig, errors)
        checked += 1

    # FastqPipeline bullet signatures
    for bullet, symbol, obj in [
        ("FastqPipeline", "FastqPipeline", precellar.FastqPipeline),
        (".with_barcode_correction", "FastqPipeline.with_barcode_correction", precellar.FastqPipeline.with_barcode_correction),
        (".with_sequencing_type", "FastqPipeline.with_sequencing_type", precellar.FastqPipeline.with_sequencing_type),
        (".with_max_reads", "FastqPipeline.with_max_reads", precellar.FastqPipeline.with_max_reads),
        (".with_middleware", "FastqPipeline.with_middleware", precellar.FastqPipeline.with_middleware),
    ]:
        m = re.search(rf"^-\s*\*\*`{re.escape(bullet)}(\([^`]*\))`\*\*", text, re.MULTILINE)
        if not m:
            errors.append(f"[{label}] {symbol}: could not find bullet signature for `{bullet}`")
            continue
        _compare_signatures(label, symbol, obj, m.group(1), errors)
        checked += 1

    # Sink headings + parameter tables
    for heading, symbol, obj, require_table in [
        ("NullSink", "sinks.NullSink", precellar.sinks.NullSink, False),
        ("BamSink", "sinks.BamSink", precellar.sinks.BamSink, False),
        ("FragmentsSink", "sinks.FragmentsSink", precellar.sinks.FragmentsSink, True),
    ]:
        m = re.search(rf"^###\s*`{heading}(\([^`]*\))`", text, re.MULTILINE)
        if not m:
            errors.append(f"[{label}] {symbol}: could not find heading `### `{heading}(...)``")
            continue
        runtime_names = _compare_signatures(label, symbol, obj, m.group(1), errors)
        checked += 1
        if require_table:
            next_h = re.search(r"^##", text[m.end() :], re.MULTILINE)
            section = text[m.end() : m.end() + next_h.start()] if next_h else text[m.end() :]
            table_names = _extract_param_table_names(section)
            missing = [n for n in runtime_names if n not in table_names]
            extra = [n for n in table_names if n not in runtime_names]
            if missing or extra:
                errors.append(
                    f"[{label}] {symbol} parameter table drift: missing={missing}, extra={extra}"
                )

    # Multi-line Python call blocks with parameter tables
    for pattern, symbol, obj in [
        (r"precellar\.sinks\.GeneQuantificationSink(\([^)]*\))", "sinks.GeneQuantificationSink", precellar.sinks.GeneQuantificationSink),
    ]:
        m = re.search(pattern, text, re.DOTALL)
        if not m:
            errors.append(f"[{label}] {symbol}: could not find signature block")
            continue
        runtime_names = _compare_signatures(label, symbol, obj, m.group(1), errors)
        checked += 1
        next_h = re.search(r"^##", text[m.end() :], re.MULTILINE)
        section = text[m.end() : m.end() + next_h.start()] if next_h else text[m.end() :]
        table_names = _extract_param_table_names(section)
        missing = [n for n in runtime_names if n not in table_names]
        extra = [n for n in table_names if n not in runtime_names]
        if missing or extra:
            errors.append(
                f"[{label}] {symbol} parameter table drift: missing={missing}, extra={extra}"
            )

    # align_with parameter table check
    m = re.search(r"^### Attaching an Aligner: `\.align_with\(\.\.\.\)`", text, re.MULTILINE)
    if m:
        next_h = re.search(r"^##", text[m.end() :], re.MULTILINE)
        section = text[m.end() : m.end() + next_h.start()] if next_h else text[m.end() :]
        runtime_names = [p[0] for p in _runtime_params(precellar.FastqPipeline.align_with)]
        table_names = _extract_param_table_names(section)
        missing = [n for n in runtime_names if n not in table_names]
        extra = [n for n in table_names if n not in runtime_names]
        if missing or extra:
            errors.append(
                f"[{label}] FastqPipeline.align_with parameter table drift: missing={missing}, extra={extra}"
            )
        checked += 1

    return checked


def main() -> int:
    errors: list[str] = []
    n_api = check_api_md(errors)
    n_pipe = check_pipeline_md(errors)
    if errors:
        print("API documentation drift detected:\n", file=sys.stderr)
        for err in errors:
            print(f"  - {err}", file=sys.stderr)
        print(
            "\nUpdate the documented signatures/parameter tables to match the compiled Python API.",
            file=sys.stderr,
        )
        return 1
    print(f"OK: {n_api} signatures in api.md and {n_pipe} entries in alignment_pipeline.md match precellar.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
