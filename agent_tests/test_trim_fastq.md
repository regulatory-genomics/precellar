---
input: sample
check: trim_check.py
---
Use the installed `precellar` package to trim paired gzip FASTQ reads to at most 50 bases. Preserve headers, order, sequences and quality strings.

Write `/work/trim.py`, a standalone Python 3 script with this interface:

    /usr/bin/python3 trim.py INPUT_DIR OUTPUT_DIR

The script reads `R1.fastq.gz` and `R2.fastq.gz` from `INPUT_DIR` and writes uncompressed `R1.fastq` and `R2.fastq` to `OUTPUT_DIR`, creating `OUTPUT_DIR` if needed. Use `precellar.utils.trim_fastq`. The package is under `/packages`; add `/packages` to `sys.path` in the script.

Run the script on `/input` and write the example outputs to `/work/R1.fastq` and `/work/R2.fastq`. Keep `/work/trim.py` and both uncompressed FASTQ outputs.
