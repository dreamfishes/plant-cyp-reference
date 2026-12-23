# Data, code and results of the paper

How well can plant P450 family names be transferred to species from orders or major groups that the reference lacks? Four methods are
compared: M1, best blastp hit against *Arabidopsis* only; M2, best blastp hit against all species; M3, one profile HMM per
family; M4, placement on a reference tree.

**Run everything from this folder** (`cd paper`).

## What is where

| Folder | Content |
|---|---|
| `data/` | the 6,221 collected records (`named_records/`), the genome-wide species (`external_test/`), the query and reference lists of every split (`splits/`), the list of source files (`raw/MANIFEST.tsv`) and tables from checking the data (`checks/`) |
| `methods/` | the four methods and the scoring (`benchmark/`), the scripts that made and tested `../reference/` (`reference_files/`), and the helpers they share |
| `results/` | the one-time test run (`test_run/`), the local trees of CYP736/CYP750 and CYP86 (`local_trees/`), the check with P450Atlas (`p450atlas_check/`), the 50 sequences used for it (`development/`), the public copies found for the reference and the test of the files in `../reference/` (`reference_files/`), and every number in the paper with its source (`numbers.tsv`) |
| `figures/` | each figure as SVG, the values behind each panel (`fig3a.tsv` = Fig. 3a), and the scripts that draw them (`scripts/`) |
| `additional_files/` | Additional files 1 to 6 |
| `protocol/` | the protocol frozen before the test, the checksums of all frozen files, and a table of old and new method numbers |
| `reproduce/` | scripts that recompute the numbers and write the Additional files |
| `rebuild_sequences/` | scripts that rebuild the protein sequences from the original sources |
| `not_runnable/` | scripts kept as a record that cannot run from this copy, with the reasons |

`data/raw/MANIFEST.tsv` and some data tables give the place of a source file in the authors' archive. The files
themselves are not here; the address, date and SHA-256 are.

## Where the numbers come from

`results/numbers.tsv` has one row per number in the text: the section (`location`), the `value`, the file it comes from (`source_file`) and how
it is computed (`source_or_algorithm`). The figures are made like this:

| Figure | Script | Read from | Values in |
|---|---|---|---|
| 1, data and design | `figures/scripts/fig1.py` | `data/named_records/`, `data/external_test/`, `data/splits/` | `figures/fig1*.tsv` |
| 2, is the family in the reference | `figures/scripts/fig2.py` | `results/test_run/folds/*/calls.tsv`, `results/test_run/controls/` | `figures/fig2*.tsv` |
| 3, comparison of methods | `figures/scripts/fig3.py` | `results/test_run/folds/*/calls.tsv` ; for the intervals in b also `results/test_run/bootstrap.tsv` | `figures/fig3*.tsv`; run time and memory (from `results/test_run/folds/*/usage.tsv`) in `figures/table_resources.tsv` |
| 4, where the errors are | `figures/scripts/fig4.py` | `results/test_run/folds/*/calls.tsv`, `results/local_trees/` | `figures/fig4*.tsv` |
| 5, how far to trust a call | `figures/scripts/fig5.py` | `results/test_run/folds/*/calls.tsv` | `figures/fig5*.tsv` |

In `results/test_run/folds/`, `order_X` leaves out one order, `group_X` a major group and `gold_X` a genome-wide species (`gold_X_order`: its
whole order). Names ending in `.all` use the broad reference, the others the main one. One row of `calls.tsv` is one query with one method;
the columns used most are:

| Column | Meaning |
|---|---|
| `input` | `full`, the whole protein; `start`, `mid`, `end`, a 110-residue fragment. Figures 2, 3a to 3c and 4 use `full` |
| `parent` | the protein; `query` is the same or its fragment |
| `truth`, `family` | published family, called family |
| `known`, `right` | 1 if the family is in the reference; 1 if the called family is the published one |
| `code` | `ok`, or why there is no regular call: `no_hit`, `no_second` (only one family was hit), `below40` (identity below 40%), `low_lwr` (placement weight below 0.8), `outside_tree` (M4 took the family from blastp because the clan has no usable tree) |
| `best`, `score`, `second`, `second_score` | best hit or family and its score; the second-best family and its score |
| `gap` | (`score` − `second_score`) / `score`, blastp only |
| `tie` | 1 if the best two hits have the same score |

The bars in Fig. 3b are 95% intervals over the 11 orders. `aggregate.py` in `methods/benchmark/` computes them: the per-order differences are drawn
10,000 times with replacement (seed 20261221, orders in alphabetical order), and the 250th and 9,750th of the sorted means are taken. The full
legends are in the paper.

## Recompute the numbers, figures and Additional files

This needs no sequences. Python 3.15.2 was used, with matplotlib 3.11.2 for the figures and openpyxl 3.1.5 for the Additional files. With
[uv](https://docs.astral.sh/uv/) they are fetched on first use; otherwise install them and use `python3` alone.

```
python3 reproduce/check_numbers.py
for i in 1 2 3 4 5; do uv run --with matplotlib==3.11.2 python figures/scripts/fig$i.py; done
uv run --with openpyxl==3.1.5 python reproduce/make_additional.py
python3 protocol/check_frozen.py
```

The first command checks every number in `results/numbers.tsv` against the result tables. Most are recomputed from single calls; the intervals of
the four planned comparisons are read from `results/test_run/bootstrap.tsv` and `results/test_run/coverage_bootstrap.tsv`. Two rows (`con.same`, `con.samelen`) compare two proteins and are
skipped until the sequences are rebuilt. The figure scripts overwrite `figures/` and stop if a value differs from the reported one. Without
sequences, Fig. 4c is drawn from the stored values in `fig4c.tsv`, which moves some points in the SVG by less than 0.001 pt. The last
command compares the frozen files and result tables with their original checksums.

## Rebuild the sequences

Only needed to run the methods again. It needs macOS (`textutil`), `pdftotext`, HMMER 3.4 and BLAST+ 2.17.0.

```
python3 rebuild_sequences/fetch_sources.py        # or: --from FOLDER, laid out like data/raw/
python3 rebuild_sequences/rebuild_sequences.py    # ends with a SHA-256 check of all seven FASTA files
python3 rebuild_sequences/test_build_ref.py && python3 rebuild_sequences/test_build_ref_v2.py
```

Checked on 22 December 2026: 33 of the 37 files needed were downloaded by the script. Three of these are web pages that
differ at every visit and are used in any version. The other four have to be placed in `data/raw/` by hand:

| File | Why |
|---|---|
| `nelson_arabidopsis.dbs.html` | address not recorded at download, and not found again on https://drnelson.uthsc.edu |
| `nelson_rice.dbs.html` | same |
| `../external_test/citrus/Cclementina_182_v1.0.protein.fa` | the Citrus Genome Database refuses scripted downloads; use a browser |
| `../external_test/citrus/cgd.html` | same; any version of the page will do |

The two Nelson files hold the *Arabidopsis* and rice records of the reference. **Without them the reference cannot be
rebuilt.** Please ask the authors. The addresses are in `MANIFEST.tsv`, and only a file with the listed SHA-256 is accepted.

`rebuild_sequences.py` replaces `data/named_records/records.tsv` and `data/checks/collection/drops.tsv` with the full versions, which
contain pieces of sequence. Do not publish them.

## Run the methods

`methods/benchmark/` is the frozen code of the test run. `search.py` (M1, M2, M3), `m4.py` with `tree.py` (M4), `score.py` and `aggregate.py` are
the methods and the scoring. `run_once.py`, which ran each split once, checks all frozen files against a git tag of the original repository and
stops here by design. M4 needs a Linux server with IQ-TREE 3.1.3, RAxML-NG 2.0.4 and EPA-ng 0.3.8; the server address and paths in the
scripts are placeholders. In the code and in `protocol/tools_v3.tsv`, "5090" is that server. MAFFT was 7.526.

The files in `../reference/` were made afterwards by the scripts in `methods/reference_files/`. With the rebuilt sequences, `methods/reference_files/build.py`
writes them, `methods/reference_files/compare.py` (10 to 20 minutes) and `python3 methods/reference_files/gaps.py search` test them with M2, and
`methods/reference_files/test_reference.py` checks them. `python3 methods/reference_files/gaps.py` without an argument needs no sequences: it makes
`results/reference_files/gaps.tsv`, the table on the front page, from the calls.

To name sequences of your own, follow the front page instead; it uses the same search as M2.

## Sources

Names and sequences come from the Cytochrome P450 Homepage (Nelson 2009), Hansen et al. 2021, and the other papers and databases listed in
Additional file 1. Please cite them as well as this work.
