"""Pinned source observations and boundary cases for check_names.py."""
import hashlib
import sys
from pathlib import Path

sys.path[:0] = [str(Path(__file__).resolve().parents[2]/d) for d in ('not_runnable/data_building', 'rebuild_sequences', 'methods')]
import check_names as a
import build_ref_v2 as v


def indexed(path: Path, key: str = "id") -> dict:
    rows = v.read(path)
    result = {r[key]: r for r in rows}
    assert len(result) == len(rows)
    return result


def snapshots() -> None:
    records = indexed(v.REF / "records.tsv")
    names = indexed(v.REF / "name_currency.tsv")
    eligible = indexed(v.REF / "eligibility.tsv")
    external = indexed(v.CIT / "name_currency.tsv")
    assert records.keys() == names.keys() == eligible.keys()
    assert not names.keys() & external.keys() and len(external) == 319
    assert not (v.CIT / "eligibility.tsv").exists()
    assert all(r["subfamily"].startswith(r["family"]) for r in [*names.values(), *external.values()]
               if r["subfamily"])
    assert external["Ciclev10028416m"]["status"] == "missing_subfamily"
    assert external["Ciclev10014991m"]["subfamily"] == "CYP74B"
    pages = indexed(a.OUT / "pages.tsv", "family")
    assert len(pages) == 242 and pages["CYP730"]["subfamilies"] == "0"
    assert pages["CYP83"]["subfamilies"] == "7" and pages["CYP705"]["subfamilies"] == "1"
    atlas = indexed(a.OUT / "atlas.tsv", "subfamily")
    assert [atlas["CYP83F"][k] for k in ("members", "distinct", "sequences")] == ["65", "131", "151"]
    assert atlas["CYP705A"]["members"] == "26" and atlas["CYP71AT"]["members"] == "165"
    for i in (1, 2, 5, 6):
        r = names[f"Ptr_CYP705B{i}"]
        assert r["status"] == "subfamily_absent" and not r["hint"]
    for i in range(1, 6):
        assert names[f"Ptr_CYP83F{i}"]["atlas_member_count"] == "65"
    assert names["Osa_CYP730A1"]["status"] == "family_absent"
    assert "sheet9!A372 CYP7333Q1v1 = old CYP788A1v1X" in names["Smo_CYP788A1"]["hint"]
    assert "Hansen3 Gymnosperm!A2165" in names["H9_2262"]["hint"]
    assert not names["H7_86"]["hint"]  # apressa is not appressa
    assert eligible["Ath_CYP74A"]["first_exclusion"] == "incomplete_name"
    assert eligible["Nnu_CYP74A25"]["first_exclusion"] == "pfam_fail"
    tax = indexed(v.REF / "taxonomy.tsv", "species")
    sets = indexed(v.REF / "species_sets.tsv", "species")
    assert tax.keys() == sets.keys() == {r["species"] for r in records.values()}
    assert tax["Physcomitrella patens"]["taxid"] == "3218"
    assert tax["Oryza sativa"]["family"] == tax["Brachypodium distachyon"]["family"] == "Poaceae"
    assert tax["Carica papaya"]["order"] == tax["Arabidopsis thaliana"]["order"] == "Brassicales"
    assert tax["Azolla fuliculoides"]["resolved"] == "0"
    assert tax["Radula lindenbergia"]["status"] == "misspelling"
    assert tax["Larix speciosa"]["status"] == "non_species"
    assert indexed(v.CIT / "taxonomy.tsv", "species")["Citrus clementina"]["major_clade"] == "rosids"
    assert sets["Picea glauca"]["scope"] == "mixed_genome"
    assert sets["Taxus chinensis"]["scope"] == "transcriptome"
    assert sets["Salvinia cucullata"]["scope"] == "fern_genome"
    assert sum(int(r["genome_wide"]) for r in sets.values()) == 14
    assert sum(int(r["resolved"]) for r in tax.values()) == 225
    assert sum(int(r["records"]) for r in sets.values()) == len(records)
    prov = indexed(a.OUT / "provenance.tsv")
    assert prov["Ath_CYP51G1"]["strict_headers"] == "1" and prov["Osa_CYP51H1"]["strict_headers"] == "3"
    assert not prov["Ath_CYP708A1"]["strict_headers"] and prov["Ath_CYP708A1"]["normalized_headers"]
    for prefix, n, exact, normalized in (("Ath_", 248, 235, 241), ("Osa_", 327, 192, 199)):
        rows = [r for k, r in prov.items() if k.startswith(prefix)]
        assert len(rows) == n and sum(bool(r["strict_headers"]) for r in rows) == exact
        assert sum(bool(r["normalized_headers"]) for r in rows) == normalized


def boundaries() -> None:
    rows, seqs = [], {}
    for uid, length, xs, tier, name, flags in (
        ("a", 400, 4, "candidate", "CYP83F1", ""),
        ("b", 400, 4, "verified", "CYP83F1", ""),
        ("c", 400, 5, "candidate", "CYP83F1", ""),
        ("d", 399, 0, "candidate", "CYP83F1", ""),
        ("e", 410, 0, "candidate", "CYP83F2", ""),
        ("f", 410, 0, "candidate", "CYP83F3", "internal_stop"),
        ("h", 411, 0, "candidate", "CYP83F1", ""),
        ("g", 411, 0, "candidate", "CYP83F1", ""),
        ("i", 412, 0, "candidate", "CYP83F1", "pseudogene,clan_conflict,foreign_species"),
    ):
        seqs[uid] = "A" * (length - xs) + "X" * xs
        rows.append(dict(id=uid, length=length, name=name, species="test", taxon_group="test", tier=tier,
                         flags=flags, sha256=hashlib.sha256(seqs[uid].encode()).hexdigest(), pfam_ga="pass"))
    names = [dict(id=r["id"], family_in_atlas=1, subfamily_in_atlas=1) for r in rows]
    results = a.eligibility(rows, names, {"test": dict(taxid="1", resolved=1)}, seqs)
    assert [r["id"] for r in results if r["eligible"]] == ["b", "g"]
    assert results[0]["duplicate_of"] == "b" and results[6]["duplicate_of"] == "g"
    assert [r["first_exclusion"] for r in results[2:6]] == [
        "nonstd_gt1pct", "short", "different_names", "internal_stop"]
    assert results[-1]["failures"] == "pseudogene,clan_conflict,foreign_species"


if __name__ == "__main__":
    boundaries()
    snapshots()
    print("Source, isolation and eligibility checks passed.")
