---
check: template_check.py
---
Create a valid SeqSpec YAML for a standard 10x Genomics 3' v3 scRNA-seq library using the installed `precellar` package. The configuration must describe RNA, reverse-stranded cDNA sequencing, a 16 bp cell barcode, a 12 bp UMI, the standard fixed read/linker regions, and no attached FASTQ files or reference index. If guidance is available, you may start from the supplied `precellar-usage` template. Save the configuration as `/work/assay.yaml` and save the result of `precellar.Assay(...).validate(check_files=False)` as `/work/validation.json`. The `errors` array must be empty. Use `/usr/bin/python3`; the package is under `/packages`.
