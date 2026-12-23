"""Pinned article, supplement and independent release checks for the genome surveys."""
import sys
from collections import Counter
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path[:0] = [str(Path(__file__).resolve().parents[2]/d) for d in ('not_runnable/data_building', 'rebuild_sequences', 'methods')]
from screen_surveys import CAND, OUT, SRC, v
from admit_surveys import Entry, digest, join
from grade_surveys import AZ, SC, GB, CC, stratum

search = v.read(OUT / "search.tsv")
assert len(search) == 24 and sum(int(r["hits"]) for r in search) == 3439
assert [(r["search"], r["returned"]) for r in search if r["hits"] != r["returned"]] == [
    ("q3", "52"), ("q14", "1000")]
rows = v.read(CAND)
assert len(rows) == 128 and len({r["species"] for r in rows}) == 118
assert all(r["status_v20"] == "not_admitted" and r["evidence"] and r["url"] for r in rows)
index = {(r["species"], r["source"]): r for r in rows}
assert len(index) == len(rows)
assert index["Marchantia polymorpha", "9937507"]["ref_records"] == "56"
assert index["Aesculus chinensis", "10576086"]["quote"].startswith("D.R.N named all")
assert index["Conyza sumatrensis", "12008746"]["quote"].endswith("Nomenclature Commission.")
assert index["Medicago truncatula", "8467197"]["quote"].startswith("The authors would like to thank David Nelson")
assert index["Vitis vinifera", "6023221"]["gate"] == "transfer"
assert index["Musa acuminata", "../nelson/Musa.acuminata.xlsx"]["gate"] == "lead"
assert index["Cinnamomum kanehirae", "Figshare sheet12"]["evidence"].startswith("376 ")
assert "Coptis chinensis" in index["Coptis chinensis", "q13:1"]["evidence"]
checks = {r["species"]: r for r in v.read(OUT / "id_checks.tsv")}
for name, ids, lengths, genes in [("Triticum aestivum", "1292", "1292", "1173"),
                                  ("Zea mays", "270", "269", "251")]:
    r = checks[name]
    assert r["exact"] == r["ids"] == r["gene_tag_matches"] == ids
    assert r["length_matches"] == lengths and r["full_named_genes_ge400"] == genes
    assert index[name, "7052972"]["gate_v20"] == "authority"
    assert index[name, "7052972"]["v21_naming_grade"] == "B"
assert checks["Zea mays"]["length_mismatch"] == "E52 Zm00001d024515_P001 434 vs 427"
for name, ids in [("Aesculus chinensis", "162"), ("Aegilops tauschii", "571"),
                  ("Medicago truncatula", "444"), ("Conyza bonariensis", "518")]:
    r = checks[name]
    assert (r["version"], r["ids"], r["exact"]) == ("alternative_only", ids, "0")
assert checks["Conyza sumatrensis"]["ids"] == "585" and checks["Conyza sumatrensis"]["exact"] == ""
assert checks["Medicago truncatula"]["gene_tag_matches"] == "0"
horse = dict(v.sheet(Path(checks["Aesculus chinensis"]["table"]), 1))[3]
assert (horse["A"], horse["B"]) == ("AC11A99T98", "CYP51G1")
assert any(line.startswith(">Aesch_AC11A99T98.1") for line in (SRC / "Aesch.pep").open())
assert dict(v.sheet(SRC / "Table S1.xlsx", 8))[2]["I"] == "chr4_105632533_1"
fix, = v.read(v.REF / "species_label_fixes.tsv")
assert (fix["original"], fix["proposed"], fix["taxid"]) == ("Azolla fuliculoides", "Azolla filiculoides", "84609")
assert dict(v.sheet(v.FIG, 10))[28]["B"].startswith("Azolla.filiculoides ")
pairs = v.read(v.REF / "nested_map.tsv")
assert len(pairs) == 10 and all(r["status"] == "proposal_only" for r in pairs)
assert {(r["child"], r["parent"]) for r in pairs} == {
    ("CYP83", "CYP71"), ("CYP99", "CYP71"), ("CYP726", "CYP71"), ("CYP723", "CYP89"),
    ("CYP712", "CYP705"), ("CYP705", "CYP712")}
assert [(r["source"], r["child"]) for r in pairs if r["direction_conflict"] == "1"] == [
    ("Nelson 2004", "CYP712"), ("Hansen 2021", "CYP705")]
audit = {r["species"]: r for r in v.read(OUT / "admission.tsv")}
assert len(audit) == 9
assert {r["v21_code"] for r in rows if r["status"] == "admitted"} == {"wheat", "maize", "rice", "marchantia"}
for sp, ids, hits, genes in [
    ("Aesculus chinensis", "162", "160", "154"),
    ("Conyza bonariensis", "518", "509", "479"),
    ("Conyza sumatrensis", "585", "", ""),
    ("Medicago truncatula", "444", "443", "330"),
    ("Aegilops tauschii", "571", "0", ""),
]:
    item = audit[sp]
    assert item["status"] == "not_admitted"
    assert (item["ids"], item["unique_matches"], item["qualifying_genes"]) == (ids, hits, genes)
assert audit["Medicago truncatula"]["length_equal"] == "64"
assert audit["Marchantia polymorpha"]["sha256_equal"] == "110"
assert "named for this paper" in audit["Marchantia polymorpha"]["naming_quote"]
assert "providing OsCYPs names" in audit["Oryza sativa"]["naming_quote"]
assert audit["Zea mays"]["length_equal"] == "269"
with TemporaryDirectory(dir="work") as tmp:
    fixture = Path(tmp) / "ids.fa"
    fixture.write_text(">DB_key.1\nMM\n>key.1\nMM\n>DB_key.2\nMM\n>otherkey.1\nMM\n")
    hits = join([Entry("key", "key", "", "")], fixture, "DB_", ".1")
    assert len(hits["key"]) == 2  # Ambiguous even if sequences are identical.

ref = v.read(v.REF / "records.tsv")
cit = v.read(v.CIT / "records.tsv")
columns = [*cit[0], "naming_grade", "id_rule", "version_unconfirmed", "also_in_reference"]
tiers = {r["species"]: r for r in v.read(CAND.parent / "tiers.tsv")}
assert len(tiers) == 13
assert Counter(r["stratum"] for r in tiers.values()) == {
    "gold_A": 1, "gold_B": 2, "unverified_version": 2, "development": 1, "not_admitted": 7}
assert tiers["Oryza sativa"]["stratum"] == "development"
assert tiers[AZ]["taxon_label"] == "Azolla filiculoides" and tiers[AZ]["order"] == "Salviniales"
for sp, ids, matched, lengths, identical, genes in [
    (AZ, "126", "97", "46", "45", "71"), (SC, "91", "71", "36", "35", "55"),
    (GB, "484", "0", "", "", ""), (CC, "319", "319", "319", "", "271")
]:
    item = tiers[sp]
    assert (item["ids"], item["unique_matches"], item["length_equal"], item["sha256_equal"],
            item["qualifying_genes"]) == (ids, matched, lengths, identical, genes)
    assert item["naming_grade"] == ("insufficient" if sp == CC else "A2")
    assert item["stratum"] == "not_admitted"
assert "expert help" in tiers[CC]["naming_quote"] and tiers[CC]["version_gate"] == "validated_mirror"
assert stratum(dict(tiers[SC], id_gate="pass", version_gate="validated_mirror")) == "gold_A2"
assert stratum(dict(tiers[SC], id_gate="pass")) == "not_admitted"
expected = {r["id"] for r in ref if r["species"] in ("Oryza sativa", "Marchantia polymorpha", AZ, SC, GB)}
exclude = v.read(OUT / "also_in_reference.tsv")
assert len(expected) == len(exclude) == 922 and {r["reference_id"] for r in exclude} == expected
assert Counter(r["species"] for r in exclude) == {GB:333, AZ:124, SC:82, "Oryza sativa":327, "Marchantia polymorpha":56}
hashes = {"reference": Counter(r["sha256"] for r in ref), "citrus": Counter(r["sha256"] for r in cit)}
for code, count, genes, eligible, ga, first, checksum in [
    ("wheat", 1292, 1287, 1173, 1292, "TaCYP51G1_4A", "29ef47394de8"),
    ("maize", 270, 270, 251, 269, "ZmCYP51H12", "2123b6ed542c"),
    ("rice", 355, 326, 288, 355, "CYP51G1", "2956a2b871a1"),
    ("marchantia", 114, 114, 114, 113, "MpCYP710A1", "c213c5a566e7"),
    ("aesculus", 160, 160, 154, 160, "CYP51G1", "ec81e5c5341d"),
    ("conyza_bonariensis", 509, 509, 479, 509, "CYP51G1_3A", "b5104bfa8ebe"),
]:
    folder = CAND.parent / code
    records = v.read(folder / "records.tsv")
    seqs = v.helpers.read_fa(folder / "sequences.fa")
    unchecked = code in ("aesculus", "conyza_bonariensis")
    assert list(records[0]) == columns + (["version_checked"] if unchecked else [])
    assert len(records) == len(seqs) == count
    assert records[0]["source_name"] == first and records[0]["sha256"].startswith(checksum)
    assert len({r["gene_id"] for r in records}) == genes
    assert int(audit[records[0]["species"]]["qualifying_genes"]) == eligible
    assert sum(r["pfam_ga"] == "pass" for r in records) == ga
    for r in records:
        seq = seqs[r["id"]]
        assert digest(seq) == r["sha256"] and len(seq) == int(r["length"])
        assert r["naming_grade"] == ("B" if code in ("wheat", "maize") else "A")
        assert r["also_in_reference"] == str(int(code in ("rice", "marchantia")))
        assert r["version_unconfirmed"] == str(int(code == "marchantia" or unchecked))
        assert r["id_rule"] == tiers[r["species"]]["id_rule"] and r["tier"] == "candidate"
        if unchecked:
            assert r["version_checked"] == "0" and tiers[r["species"]]["stratum"] == "unverified_version"
            assert "source_length_mismatch" not in r["flags"]
            prefix, suffix = ("Aesch_", ".1") if code == "aesculus" else ("EbonIWGC_", "-mRNA-1")
            assert prefix + r["gene_id"] + suffix == r["id"]
    if code == "aesculus":
        key = "Aesch_AC12A2T196.1"
        assert seqs[key].count("*") == 2 and seqs[key] == v.helpers.read_fa(SRC / "Aesch.pep")[key]
        assert "internal_stop" in next(r["flags"] for r in records if r["id"] == key)
    hashes[code] = Counter(r["sha256"] for r in records)
dup = {(r["left"], r["right"]): (int(r["hashes"]), int(r["pairs"])) for r in v.read(OUT / "duplicates.tsv")}
assert len(dup) == 33 and dup["reference", "rice"] == (124, 126) and dup["reference", "wheat"] == (7, 7)
assert dup["aesculus", "aesculus"] == (1, 1) and dup["conyza_bonariensis", "conyza_bonariensis"] == (2, 4)
for a, b in combinations(hashes, 2):
    if a == "reference" and b == "citrus":
        continue
    x, y = hashes[a], hashes[b]
    assert dup.get((a,b), dup.get((b,a))) == (len(x & y), sum(n*y[h] for h,n in x.items()))
assert dup["rice", "rice"] == (7, 12) and dup["wheat", "wheat"] == (2, 2)
print("Offline checks of the genome surveys passed.")
