# Precellar agent tests

These tasks test whether an agent can use the installed `precellar` package:

- `test_repair_seqspec.md`: repair a broken SeqSpec YAML and validate it.
- `test_trim_fastq.md`: write a reusable paired-FASTQ trimming script and run it.
- `test_template_assay.md`: create a valid 10x RNA v3 SeqSpec configuration.

The checks live beside each task and are trusted test code. Set up a package readable by `/usr/bin/python3` first. For a quick local test, the existing prepared package is:

```sh
cd /home/litian/tachyon-project/precellar
export EVOLVE=/home/litian/tachyon-project/gewu-evolve/validation/report-1225/final/gewu-evolve-standard-x86_64-debug/gewu-evolve
export EVOLVE_PYTHON_PACKAGES=/home/litian/tachyon-project/gewu-evolve/validation/preparation-1798048810378421069/stripped
```

For a newly built Precellar wheel, install it into an isolated directory and point `EVOLVE_PYTHON_PACKAGES` there instead:

```sh
mkdir -p /tmp/precellar-packages
/usr/bin/python3 -m pip install --no-deps --target /tmp/precellar-packages /path/to/precellar-*.whl
export EVOLVE_PYTHON_PACKAGES=/tmp/precellar-packages
```

## Preview without model calls

```sh
$EVOLVE . --plan
$EVOLVE . --collect-only
```

`--plan` does not import Precellar code or start a model call. It should show two groups (`tool_only` and `tool_with_skill`), six trials, the `precellar` target in both groups, `skills/precellar-usage` only in the second group, and `prerequisites` pending.

## Run a small live test

Make sure your configured GeWu provider is available, then submit:

```sh
export GEWU_LLM_CONFIG="$HOME/.env"
$EVOLVE . --mode assess --wait --no-web --allow-check --intent precellar-smoke
```

There are three tasks, two groups and one repetition, so this is six Subject trials. The tool-only baseline may fail some tasks; inspect both groups rather than treating exit code `1` as a harness error. For a more stable comparison, raise `repeat` in `gewu.yaml` to `3` after this smoke run.

`--allow-check` accepts the trusted checks under `agent_tests/`. Keep the original project tree unchanged after runs; Evolve writes job state to `.gewu-evolve/`, which is ignored by Git.

## Inspect and review

```sh
$EVOLVE report precellar-smoke
$EVOLVE export precellar-smoke --output ../precellar-smoke-export
$EVOLVE review precellar-smoke --wait --no-web
$EVOLVE issues
```

Look at:

- `rows[].verdict` and `rows[].status` for each group.
- `rows[].diagnosis` for execution status, evaluated values, attribution and evidence gaps.
- `comparison.pairs[].metrics` and `comparison.coverage` for paired token, elapsed-time and workspace-call metrics.
- `issues` for proposals from the Reviewer; they do not change scores.

The prepared package in the commands above is the historical compatible package that accompanies this workspace. Rebuild or install a new wheel when testing a new Precellar change.
