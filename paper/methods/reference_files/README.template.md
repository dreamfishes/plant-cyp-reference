# Named plant P450 (CYP) proteins, ready to use as a reference

Published, named cytochrome P450 proteins from land plants, for naming the P450 genes of a new genome or transcriptome at
the family level. The commands for that are on the [front page](../README.md); this page describes the files. The full set is the strict reference of the paper in this repository: 4,603 sequences.

**This folder holds {{PUBLIC}} of them.** The other {{ABSENT}} are not here, because we found no copy with clear terms of
reuse. They are listed, with their source and SHA-256, in `not_included.tsv`. One command fetches them from the original
sources and checks each one (run it in the top folder):

```
python3 reference/complete.py
```

It needs only Python (3.9 or later) and a network connection, and writes the completed files to `full/`, with their own
`reference.tsv`: {{COMPLETED}} sequences when we ran it on 23 December 2026. The other {{SHORT}} are listed in `full/still_missing.tsv`.

> **If you work on ferns or gymnosperms, run `complete.py` first and use the files in `full/`.** Without it, 293 of 427 fern
> sequences and 524 of 1,323 gymnosperm sequences are missing.

Sequences, with families in parentheses:

| Group | Full set | In this folder | After `complete.py` |
|:--|--:|--:|--:|
{{REUSE}}

Not in this folder at all: {{LOST}}. The families are {{LOSTFAM}}; all but CYP752 (moss) and CYP805 (gymnosperms) are fern families.
Families still absent after `complete.py`: {{SHORTFAM}}.

## Which file

| File | Use it for | Sequences | Species | Families |
|:--|:--|--:|--:|--:|
{{SIZES}}

- **For blastp, use `plant_cyp_all.fa`, whatever plant you study** (from `full/` if you ran `complete.py`). In an exploratory
  test, the flowering plant file alone did as well for flowering plants. The gymnosperm and non-seed files alone did worse.
- `plant_cyp_representatives.fa` is for trees, not for naming by best hit.
- The three group files do not overlap, and together they are `plant_cyp_all.fa`. `full/` has these four files, completed, but no representatives.
- `reference.tsv` has one row per sequence in this folder. **The name and the sequence have separate sources**: `name_source`
  says who published the CYP name and where; `sequence_source`, `sequence_accession` and `sequence_licence` say which public
  record has the identical sequence. That record may use another name, or none.
- Headers look like `>Ath_CYP51G1 CYP51G1 Arabidopsis thaliana`: a stable ID, the name, the species.
- Representatives were chosen by a fixed rule: within each family of each major plant group (angiosperms, gymnosperms,
  ferns, lycophytes, mosses, liverworts, hornworts), the sequence with the highest mean identity to the others. Only sequences in this folder were candidates.

## A tree with the close families

Run this in the top folder after the commands of the [front page](../README.md). Put in the ID of your protein (`q`) and the families to compare (`fam`):
the best and the second-best one in `families.tsv`, and any other family in `hits.tsv` with nearly the same score. Use `reference/` instead of
`reference/full/` if you did not run `complete.py`. Names are put first, so that the tips can be read:

```
awk -v q='YOUR_ID' '/^>/ {keep = $1 == ">" q} keep' p450.fa > query.fa
awk -v fam='CYP736|CYP750' '/^>/ {keep = $2 ~ "^(" fam ")[A-Z]"} keep' reference/full/plant_cyp_all.fa > close.fa
cat reference/plant_cyp_representatives.fa close.fa | awk '/^>/ {keep = !seen[$1]++} keep' | sed -E 's/^>([^ ]+) ([^ ]+).*/>\2_\1/' | cat - query.fa > for_tree.fa
mafft --auto for_tree.fa > aligned.fa
iqtree -s aligned.fa -m MFP -B 1000 -T AUTO
```

The tree search can take long, and newer versions of the program are called `iqtree2` or `iqtree3`. If your protein lies inside a well-supported clade of one family, that family is the best name. If it lies outside all of them, or support is
weak, call it unassigned, closest to that family. The representatives show the wider surroundings. They were chosen from this folder only and have no
fern sequence for {{NOFERN}} of the 71 fern families, so for ferns do not rely on them alone.

## Reading the result

The score gap is explained on the front page. The numbers here come from the same test: 11 plant orders were removed from the reference,
one at a time, and their 2,034 sequences were named by the best blastp hit. The result with the full set is the planned test of the paper; the
other two columns are exploratory reruns made afterwards.

| | Full set | In this folder | After `complete.py` |
|:--|--:|--:|--:|
| Published family returned, mean of the 11 orders | 85.6% | 84.5% | 85.6% |
| Published family returned, all queries together | 87.3% | 85.9% | 87.3% |
| The same for the 363 fern queries | 77.7% | 73.3% | 77.7% |
| Queries whose family is missing from the reference | 130 | 160 | 130 |
| of these, best hit with at least 40% identity | 51 | 62 | 51 |
| Family present but another one called | 128 | 127 | 128 |
| of these, best hit with at least 55% identity | 73 | 74 | 73 |
| of these, CYP736 and CYP750 confused | 107 | 104 | 107 |

- **Identity is a weak guard**, both the 40% rule for families and the 55% rule for subfamilies.
- When a small family nested in a large one is missing, the large family can be called with a clear gap (CYP99 in CYP71).
- Build a tree when the gap is small, the identity is near or below 40%, the call falls on a boundary such as CYP736/CYP750, the
  sequence is a fragment, or your conclusion depends on this gene. A family name is not a function.

## Limits

- **Flowering plants are represented by only 8 species**: *Amborella trichopoda*, *Arabidopsis thaliana*, *Brachypodium
  distachyon*, *Carica papaya*, *Nelumbo nucifera*, *Oryza sativa*, *Populus trichocarpa* and *Solanum tuberosum*.
- **A family that is not in the reference is always called wrongly**, as the nearest family that is there.
- **Names are those published by each source.** They are not current rulings of the P450 nomenclature committee. New families
  and subfamilies should be named by the committee.
- {{CONFLICTS}} sequences have an entry in the column `name_conflict`: another source gives a different name to the same or a
  nearly identical sequence of the species, or a genome survey gives another family name to a close relative. We do not know
  which name is right. The check covers only the sources collected for the paper.
- Many sequences come from transcriptomes, and some are incomplete (column `notes`).
- 124 sequences labelled *Picea glauca* in one compilation have an unreliable species label. They are not in these files.

## Where the sequences come from, and terms of reuse

Please cite the source of the names (`name_source`). Most names come from the supplement of Hansen et al. 2021 (article under
CC BY-NC-ND 4.0) and from the Cytochrome P450 Homepage (no licence statement found). A sequence is in this folder only if an
identical copy was found on 23 December 2026 in UniProt or UniParc (CC BY 4.0), GenBank/ENA/DDBJ, RefSeq or Ensembl Plants (the
databases place no restrictions; submitters may hold rights), the 1KP protein files (GigaDB 10.5524/100627, CC0) or the *Ginkgo*
genome (GigaDB 10.5524/100209 and 100613, CC0). These are facts about where copies are, not legal advice.
Two groups rest on weaker evidence and can be filtered by `sequence_source`: 196 sequences whose database entry was withdrawn and that are
now only in UniParc (`UniParc`), and 63 that have no protein copy but lie within our translation of a GenBank nucleotide record (`GenBank nucleotide`).

`not_included.tsv` lists the rest: name, species, family, source article or page, place in the source file, length and SHA-256.

- `near_match` ({{NEAR}}): a public record of the same species contains the sequence, is contained in it, or differs by at most
  5 residues. Its accession is given. **It is not identical and is not the same sequence.**
- `unclear` ({{UNCLEAR}}): no such record was found.

What `complete.py` cannot get: the two files of the P450 Homepage that we used for *Arabidopsis* and rice are no longer linked
there, and their addresses are not known. They hold 197 of the missing sequences (73 and 124). Two older pages of the same site
have some of them; {{SHORT}} remain. For these, `closest_public_accession` gives the nearest public record, for orientation only.
If you have the two files, put them into `downloads/` as `nelson_arabidopsis.dbs.html` and `nelson_rice.dbs.html` and run the
command again. If you have rebuilt the data set of the paper, run
`python3 reference/complete.py --fasta paper/data/named_records/sequences.fa`; it completes all 4,603.
