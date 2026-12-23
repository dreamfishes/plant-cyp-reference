"""Checks on the frozen exports; no searches or classification."""
import hashlib
import sys
from collections import Counter
from pathlib import Path

sys.path[:0] = [str(Path(__file__).resolve().parents[1]/d) for d in ('rebuild_sequences', 'methods')]
from build_ref_v2 import CIT, QC, REF, b, helpers, read

# Inspected in the original sheets / GenBank translation qualifiers / FASTA.
PINS = {
    "H4_3": ("CYP51G1", 479, "MLLFGSLA", "KRRQLICE"),
    "H5_7": ("CYP51G1", 485, "MEVPDVFS", "KYRRRKLT"),
    "H6_3": ("CYP51G1", 441, "PLIGGLLK", "VHYKRRIL"),
    "H7_6": ("CYP77M1", 469, "MWAWLLLL", "LKAVVRER"),
    "H8_5": ("CYP51G52", 499, "MEFQFLES", "KRRRLQIE"),
    "H9_3": ("CYP51G1", 486, "MSVLPIYV", "RRVLSVQ"),
    "H9_4": ("CYP51G1", 487, "MDFIQNMY", "RRPLSVD"),
    "Fang_45": ("CYP51G1", 503, "MGDAEMQG", "RRQLTCDX"),
    "Fang_84": ("PgCYP94A2", 524, "MLDLNSSS", "VRLKSRR"),
    "UTS77781.1": ("GbCYP7005C1", 484, "MEYLDLIP", "FRVLEKNI"),
    "ART92260.1": ("CYP79A117", 567, "MENVSRFI", "RLPRILYP"),
    "ATG29894.1": ("TcCYP720B23", 485, "MEQLIYSI", "RLYSRADE"),
    "Miet_336": ("PsCYP716B1", 493, "MVWKEAVS", "IKLVPHD"),
}


def check(folder: Path, count: int) -> tuple[dict, dict]:
    records = read(folder / "records.tsv")
    tab = {x["id"]: x for x in records}
    fa = helpers.read_fa(folder / "sequences.fa")
    assert len(tab) == len(records) == count and fa.keys() == tab.keys()
    for uid, x in tab.items():
        assert int(x["length"]) == len(fa[uid])
        assert hashlib.sha256(fa[uid].encode()).hexdigest() == x["sha256"]
        assert Path(x["source_file"]).is_file() and x["source_url"].startswith("https://")
        assert x["source_record"] and x["source_date"] and x["naming_authority"]
        assert x["pfam_ga"] in {"pass", "fail"}
        if x["tier"] == "verified":
            assert x["accession"] and not x["flags"] and x["pfam_ga"] == "pass"
        else:
            assert x["tier"] == "candidate"
    return tab, fa


ref, seq = check(REF, 6221)
ext, external = check(CIT, 319)
assert ref.keys().isdisjoint(ext) and ref.keys() == seq.keys()
assert not any("Citrus" in x["species"] or "external_test" in x["source_file"] for x in ref.values())
assert all(x["source"] == "Citrus" and "external_only" in x["flags"] for x in ext.values())
assert not ({x["sha256"] for x in ref.values()} & {x["sha256"] for x in ext.values()})
assert list(ref.values())[0].keys() == list(ext.values())[0].keys()
for uid, original in helpers.read_fa(b.OUT / "plant_cyp_ref.fa").items():
    assert seq[uid] == original
for uid, (name, length, start, end) in PINS.items():
    s = seq[uid]
    assert (ref[uid]["source_name"], len(s)) == (name, length), uid
    assert s.startswith(start) and s.endswith(end), uid
for fam, row in [("CYP749", 74), ("CYP864", 186), ("CYP865", 187)]:
    found = [x for x in ref.values() if x["family"] == fam and x["source"].startswith("Nelson")]
    assert found and all(x["clan"] == "72" and x["clan_source"].endswith(f"B{row}") for x in found)
assert "CYP79GY117 = old CYP79A117X" in ref["ART92260.1"]["alternative_names"]
assert ref["Ath_CYP51G1"]["alternative_names"] == "CYP51A2"
assert ref["Miet_374"]["accession"] == ref["Miet_378"]["accession"] == "XP_002965726.1"
assert ref["Miet_374"]["name"] != ref["Miet_378"]["name"]
assert ref["Nnu_CYP74A25"]["pfam_ga"] == "fail"
pin = ext["Ciclev10014991m"]
assert (pin["source_record"], pin["alternative_names"], pin["name"], pin["length"], pin["clan"]) == (
    "Table S1!G4", "Ccl-CYP74B2", "CYP74B10", "499", "74")
assert ext["Ciclev10019709m"]["source_record"] == "Table S1!G322"
assert len({x["gene_id"] for x in ext.values()}) == 301
hansen = {(x["species"], x["sha256"]) for x in ref.values() if x["source"].startswith("Hansen_")}
for source, species, count, shared in [
    ("Fang", "Picea glauca", 124, 0), ("Fang", "Physcomitrella patens", 34, 34),
    ("Forman", "", 15, 6), ("Luck", "", 7, 6), ("Liao", "", 112, 111), ("CYP716", "", 15, 3),
]:
    entries = [x for x in ref.values() if x["source"] == source and (not species or x["species"] == species)]
    assert len(entries) == count and sum((x["species"], x["sha256"]) in hansen for x in entries) == shared
for field in ("species", "source"):
    flow = read(QC / f"{field}_flow.tsv")
    kept = Counter(x[field] for x in [*ref.values(), *ext.values()])
    drops = Counter(x[field] for x in read(QC / "drops.tsv"))
    assert len(flow) == len(kept.keys() | drops.keys())
    for row in flow:
        label = row[field]
        assert int(row["kept"]) == kept[label] and int(row["dropped"]) == drops[label]
        assert int(row["seen"]) == kept[label] + drops[label]
        assert sum(map(int, list(row.values())[4:])) == drops[label]
for tier in ("verified", "candidate", "all"):
    matrix = read(QC / f"family_species_{tier}.tsv")
    expected = Counter((x["family"], x["species"]) for x in ref.values() if tier in ("all", x["tier"]))
    assert {(m["family"], k): int(v) for m in matrix for k, v in m.items() if k != "family" and int(v)} == expected
print("Pins, legacy identity, tiers, quarantine, hashes, flows and family matrices passed")
