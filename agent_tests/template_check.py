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


def flatten_regions(items):
    for item in items or []:
        yield item
        yield from flatten_regions(item.get("regions"))


def assess(artifacts):
    config = artifacts / "assay.yaml"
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
        regions = list(flatten_regions(document.get("library_spec")))
        has_barcode = any(
            region.get("region_type") == "barcode"
            and region.get("min_len") == 16
            and region.get("max_len") == 16
            for region in regions
        )
        has_umi = any(
            region.get("region_type") == "umi"
            and region.get("min_len") == 12
            and region.get("max_len") == 12
            for region in regions
        )
        fixed = {
            "illumina_p5": 29,
            "truseq_read1": 29,
            "truseq_read2": 34,
            "illumina_p7": 24,
        }
        has_fixed = all(
            any(
                region.get("region_type") == region_type
                and region.get("min_len") == length
                and region.get("max_len") == length
                for region in regions
            )
            for region_type, length in fixed.items()
        )
        return (
            validation.get("errors") == []
            and isinstance(report, dict)
            and report.get("errors") == []
            and str(document.get("chemistry_strandedness", "")).lower() == "reverse"
            and "rna" in (document.get("modalities") or [])
            and has_barcode
            and has_umi
            and has_fixed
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
