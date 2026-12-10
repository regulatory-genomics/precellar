"""Hi-C preprocessing through the shared Rust core."""
import json

try:
    import precellar_hic as _backend
except ModuleNotFoundError as error:
    if error.name != "precellar_hic":
        raise
    raise ModuleNotFoundError(
        "Hi-C support requires: pip install 'precellar[hic]'",
        name="precellar_hic",
    ) from error


def run(config):
    """Process FASTQ or a seqspec assay and atomically publish a .pairs file.

    See docs/hic.md for configuration and supported alignment profiles.
    Returns contact, duplicate and input QC counts as a dictionary.
    """
    return json.loads(_backend.run_json(json.dumps(config)))
