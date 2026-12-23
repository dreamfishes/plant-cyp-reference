# Scripts that cannot run from this copy

They are kept to show what was done. Their output is included, in the folder given below.

| Folder | What it did | Why it cannot run here | Output |
|---|---|---|---|
| `data_building/` | checked the collected names (`check_names.py`), and screened, admitted and graded the genome surveys (`screen_surveys.py`, `admit_surveys.py`, `grade_surveys.py`) | reads archived web pages, search results and articles that are not redistributed and have since changed online | `data/checks/`, `data/external_test/` |
| `development_run/` | ran the methods on the ten development species | needs the rebuilt sequences and the authors' two servers; `dell.sh` also calls helper scripts of that server | `results/development/` (only the 50 sequences used for the P450Atlas check) |
| `local_trees/` | made the trees of CYP736/CYP750 and CYP86 and tested their topology; `check_fang.py` checked the 124 records labelled *Picea glauca* | needs the rebuilt sequences and the working folder of the tree server; `check_fang.py` also needs a UniProt download of ginseng P450 proteins (the query is in the script) | `results/local_trees/` |
| `reference_files/` | looked for a public copy of every sequence of the reference (`find_public_copies.py` downloads, `classify_copies.py` compares) | needs the rebuilt sequences and about 500 MB from databases that change, so a new run would not give the same tables | `results/reference_files/` (the tables of public copies and of differing names) |
| `p450atlas_check/` | read the result pages of P450Atlas for 50 sequences | the saved pages show the sequences and are not redistributed | `results/p450atlas_check/` |
