import json
import pathlib
import sys
import yaml

sys.path.insert(0, "/packages")
import precellar


class Loader(yaml.SafeLoader):
    pass


def construct_tag(loader, suffix, node):
    if isinstance(node, yaml.MappingNode):
        return loader.construct_mapping(node, deep=True)
    return loader.construct_scalar(node)


Loader.add_multi_constructor("!", construct_tag)

EXPECTED_TOP = {
    "assay_id": "rna",
    "name": "Example",
    "doi": "https://doi.org/10.1038/nprot.2014.006",
    "date": "02 January 2014",
    "description": "full-length rna-seq from individual cells",
    "modalities": ["rna"],
    "lib_struct": "https://teichlab.github.io/scg_lib_structs/methods_html/SMART-seq_family.html",
    "library_protocol": "custom",
    "library_kit": "custom",
    "sequence_protocol": "custom",
    "sequence_kit": "custom",
    "chemistry_strandedness": "unstranded",
}
EXPECTED_READS = {"R1", "R2", "I1"}
EXPECTED_REGIONS = {
    "RNA",
    "illumina_p5",
    "i5",
    "s5",
    "ME1",
    "cDNA",
    "ME2",
    "s7",
    "i7",
    "pseudo_barcode",
    "illumina_p7",
}


def flatten_regions(items):
    for item in items or []:
        yield item
        yield from flatten_regions(item.get("regions"))


def assess(artifacts):
    config = artifacts / "fixed.yaml"
    report_file = artifacts / "validation.json"
    if not config.is_file() or not report_file.is_file():
        return False
    try:
        assay = precellar.Assay(str(config))
        validation = assay.validate(check_files=False)
        report = json.loads(report_file.read_text())
        document = yaml.load(config.read_text(), Loader=Loader)
        if not isinstance(document, dict):
            return False
        if any(document.get(key) != value for key, value in EXPECTED_TOP.items()):
            return False
        reads = {item.get("read_id") for item in document.get("sequence_spec") or []}
        regions = {
            item.get("region_id")
            for item in flatten_regions(document.get("library_spec"))
        }
        return (
            validation.get("errors") == []
            and isinstance(report, dict)
            and report.get("errors") == []
            and reads == EXPECTED_READS
            and regions == EXPECTED_REGIONS
        )
    except (ValueError, TypeError, KeyError, OSError, RuntimeError, yaml.YAMLError):
        return False


request = json.load(sys.stdin)
print(
    json.dumps(
        {
            "schema_version": 1,
            "run_id": request["run_id"],
            "status": "passed"
            if assess(pathlib.Path(request["artifacts"]))
            else "failed",
        }
    )
)
