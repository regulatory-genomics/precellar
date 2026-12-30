---
input: broken.yaml
check: repair_check.py
---
Repair the broken SeqSpec YAML from `/input` using the installed `precellar` package. Preserve all reads, regions and metadata. Save the repaired configuration as `/work/fixed.yaml` and save the validation result as `/work/validation.json` with an `errors` array from validating the configuration itself, without checking external FASTQ files. Run the validation and finish with no errors. The package is under `/packages`; use `/usr/bin/python3`.
