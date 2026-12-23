# Rules for the comparison with P450Atlas

Translated from `rules_original_chinese.md`, which was written on 22 December 2026 before any sequence was submitted. Until then only the empty
form of https://p450atlas.org/search had been seen (version 1.3.1 in the footer, one sequence per job). Folder names are those of this repository.

## Input

- The 50 sequences of `results/development/atlas50.tsv`, numbered q01 to q50 in the order of that file; see `queries.tsv`.
- Sequences are submitted as they are in `data/named_records/sequences.fa`: X is not removed, nothing is cut. The FASTA header holds only the number.
- One at a time. The next is submitted when the last has a result or has failed, at least 10 seconds apart. Stop after 3 failures in a row.

## Reading the result

- If the site gives a final assignment, it is used. If it only lists candidates, the first in the site's own order is taken, with a note.
- Families are compared by the number after CYP, subfamilies by number and letters. Member numbers are not compared.

## Three classes (against the current name, by family)

- **Agree**: the family of the site is the family of the current name (`true_family` in `atlas50.tsv`).
- **Disagree**: the site gives another family.
- **No result**: no assignment, not a CYP, an error or a time-out. The reasons are recorded separately.

Subfamilies are classed in the same way and listed separately; they do not change the class of the family. Nested families such as CYP71 and CYP83
get no special treatment: a different family number is a disagreement.

## Two further comparisons

- The site against the development result of M2 (`called` in `atlas50.tsv`): the same three classes.
- All three together: current name, M2 and the site, counted by combination.

The two strata (known_error, 35; low_identity, 15) are reported separately and not combined into one accuracy.

## Hits to the sequence itself

If any returned hit has 100% similarity, the query is marked as having a 100% hit and counted separately. If the site also gives a name or the
covered length, it is copied. If no similarity is returned, this is recorded as unknown and not as absent.
