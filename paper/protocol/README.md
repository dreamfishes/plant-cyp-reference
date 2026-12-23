# The frozen protocol

`protocol_v3.md` was frozen before the test was run. It is in Chinese and has not been changed. In short:

- Development used ten species only. All test splits were run once, after the freeze. A split could be repeated only if it had
  failed before any score was written.
- Main test: leave out one order at a time (orders with at least 30 queries). Also: leave out a major plant group, and
  genome-wide species graded A (*Marchantia*), B (wheat, maize), C (*Citrus*) or "version not confirmed" (*Aesculus*, *Conyza*).
- Published names are the truth and are scored strictly. A missing answer counts as not correct.
- Four comparisons carry intervals: M3 and M4 against M2 on known families, the coverage control (true family cut to one
  species, 20 draws), and M2 against M1 on all queries. 10,000 bootstrap resamples over orders; equivalence margin 1 point.
- 110-residue fragments from the start, middle and end of the P450 domain, for the development and grade A to C species.
- Everything else is exploratory or descriptive.

**The method numbers differ.** This summary, the paper and every other file here use M1 to M4. The protocol uses the older numbers:

| In the paper | In the protocol | Method |
|---|---|---|
| M1 | M1 | best blastp hit, *Arabidopsis* reference |
| M2 | M2 | best blastp hit, multi-species reference |
| M3 | M4 | one profile HMM per family |
| M4 | M6 | placement on a reference tree |
| M5, M6 | M3, M5 | two candidates dropped during development |

| File | Content |
|---|---|
| `protocol_v3.md`, `protocol_v2.md` | the protocol, and the earlier version it refers to |
| `method_numbers.tsv` | the table above |
| `freeze_v3.tsv` | the 188 frozen files with their SHA-256, under their original paths (`frozen_files.tsv` in Additional file 2) |
| `files_here.tsv` | the same files and the result tables of the test run: original path, path here, original SHA-256, what was changed |
| `check_frozen.py` | turns the method numbers back and compares each file with its original SHA-256 |
| `tools_v3.tsv` | program versions |

Deviations from the protocol are listed in `additional_files/Additional_file_2_protocol.zip`.

## Frozen files with other changes

For publication, these files were edited beyond the method numbers, so their SHA-256 cannot be recovered. No name, identifier, call,
parameter or step of a method was changed. "Paths" are the new folder names, "wording" is comments, messages and names of scratch folders.

| File | Changes |
|---|---|
| `data/external_test/candidates.tsv` | e-mail address removed from a quoted sentence |
| `data/external_test/maize/records.tsv` | e-mail address removed from a quoted sentence |
| `data/external_test/rice/records.tsv` | e-mail address removed from a quoted sentence |
| `data/external_test/tiers.tsv` | e-mail address removed from a quoted sentence |
| `data/external_test/wheat/records.tsv` | e-mail address removed from a quoted sentence |
| `data/named_records/records.tsv` | pieces of protein sequence removed from copied source headers |
| `methods/benchmark/workstation.sh` | method numbers; server address and paths replaced by placeholders; wording; paths |
| `methods/benchmark/aggregate.py` | method numbers; paths |
| `methods/benchmark/common.py` | paths |
| `not_runnable/development_run/dell.sh` | method numbers; server address and paths replaced by placeholders; wording; paths |
| `methods/benchmark/freeze.py` | paths |
| `methods/benchmark/m4.py` | method numbers; wording |
| `not_runnable/development_run/mac.sh` | method numbers; paths |
| `methods/benchmark/make_splits.py` | wording; paths |
| `methods/benchmark/rehearse.py` | wording |
| `not_runnable/development_run/run.sh` | method numbers; paths |
| `methods/benchmark/run_once.py` | method numbers; paths |
| `methods/benchmark/score.py` | method numbers; paths |
| `methods/benchmark/test_bench.py` | method numbers; paths |
| `methods/benchmark/tree.py` | server address and paths replaced by placeholders |
| `methods/evaluate.py` | wording; paths |
| `methods/helpers.py` | wording |

The `SHA256SUMS` files in `data/checks/` list the files before these edits. In `results/numbers.tsv` the sentence column is empty.
