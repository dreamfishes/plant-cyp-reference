# Named plant cytochrome P450 sequences, and how well their family names transfer

- **To name the P450s of your species**, follow this page. The sequences are in [`reference/`](reference/README.md).
- **To check or repeat the paper**, go to [`paper/`](paper/README.md).

## 1. Get the reference

`reference/` holds **3,176 named P450 proteins** of 193 land plant species, ready to use. The paper used 4,603. For the other 1,427 we found no
copy with clear terms of reuse. One command (Python 3.9 or later, about a minute) fetches 1,352 of them from the original sources, checks
them and writes the completed set to `reference/full/`. The last 75, from *Arabidopsis* and rice, cannot be fetched at present.

```
python3 reference/complete.py
```

> **Ferns or gymnosperms? Run this command first.** Without it, 293 of 427 fern sequences and 524 of 1,323 gymnosperm sequences are missing.

## 2. Compare your proteins with it

You need HMMER, BLAST+ and the predicted proteins of your species, saved as `proteins.fa` in the top folder of the repository. Run everything there.
The first line takes the completed set if you made it. Then the P450s are found, compared with all named sequences, whatever group your species
belongs to, and their families listed:

```
R=reference; [ -d reference/full ] && R=reference/full; echo "Using $R"
hmmsearch --cut_ga --noali --tblout p450.tbl -o /dev/null paper/data/raw/PF00067.hmm proteins.fa
grep -v '^#' p450.tbl | awk '{print $1}' | sort -u > p450.ids
awk 'NR==FNR {want[$1]; next} /^>/ {keep = (substr($1, 2) in want)} keep' p450.ids proteins.fa > p450.fa
makeblastdb -in $R/plant_cyp_all.fa -dbtype prot -out plant_cyp
blastp -query p450.fa -db plant_cyp -max_hsps 1 -max_target_seqs 5000 -num_threads 8 -outfmt "6 qseqid sseqid pident length evalue bitscore" -out hits.tsv
python3 paper/methods/name_families.py hits.tsv $R/reference.tsv > families.tsv
```

The first step can miss short or very divergent P450s. If one that you expect is not in `p450.ids`, add it to `p450.fa` by hand.

## 3. Read the result

`families.tsv` has one row per query. Look at `gap` first: (best bit score − best bit score of any other family) / best bit score.
It is empty if only one family was hit.

| Queries named as published, of all queries with this gap | `reference/` | `reference/full/` |
|:--|--:|--:|
| gap at least 0.2 | 1,416 of 1,425 | 1,458 of 1,467 |
| gap below 0.2 | 331 of 609 | 318 of 567 |
| one genome (*Marchantia*), gap at least 0.2 | 96 of 104 | 97 of 105 |

- **Gap at least 0.2, identity well above 40% and at least 400 residues:** accept the family provisionally. **All others:** make a
  [tree with the close families](reference/README.md#a-tree-with-the-close-families).
- **A family that is not in the reference always gets a wrong name**, sometimes with a large gap (the 9 failures in the first row) or
  with more than 40% identity.
- CYP736 and CYP750 of gymnosperms are easily confused. The table covers proteins of at least 400 residues.
- These are family names, not official gene names, which are given by the nomenclature committee (https://drnelson.uthsc.edu).

The table is exploratory: 0.2 was chosen after the results were seen. Rows 1 and 2 are the 2,034 proteins of the main test (gymnosperms, ferns,
lycophytes, liverworts; the whole order of the query removed from the reference), row 3 is one liverwort genome with only that species removed.
For 5 of its 8 failures, two published sources disagree about the name. More on files, limits and sources: [`reference/README.md`](reference/README.md).

## Licence, citation, errors

Code: MIT (`LICENSE`). Tables, figures, trees and documents by the authors: CC BY 4.0 (`LICENSE-DATA.txt`). Sequences and names keep the terms of
their source. To cite this repository, see `CITATION.cff`; the citation of the paper will be added on publication; please also cite the sources of the names you use, listed in
`reference/reference.tsv`. To report an error, open an issue; for a wrong name or species label, give the identifier and the source that shows the right one.
