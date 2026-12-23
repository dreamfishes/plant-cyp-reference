"""Grade the naming evidence: apply protocol 2.1 and the explicit development exception to all test sets."""
import re
import sys
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

sys.path[:0] = [str(Path(__file__).resolve().parents[2]/d) for d in ('not_runnable/data_building', 'rebuild_sequences', 'methods')]
from admit_surveys import BASE, EXTERNAL, FULL, OS, OUT, digest, v

RAW = BASE / "v21c"
GB = "Ginkgo biloba"
AZ = "Azolla fuliculoides"  # Keep the reference label even when resolving taxonomy.
SC = "Salvinia cucullata"
CC = "Citrus clementina"
CLADES = {"Poales": "Liliopsida", "Marchantiales": "Marchantiophyta", "Asterales": "asterids",
          "Fabales": "rosids", "Sapindales": "rosids"}


def stratum(row: dict) -> str:
    if row["species"] == OS and row["code"] == "rice":
        return "development"
    grade = row["naming_grade"]
    if grade not in ("A", "A2", "B") or any(row[k] != "pass" for k in ("genome_wide", "id_gate", "gene_gate")):
        return "not_admitted"
    if row["version_gate"] in ("exact", "validated_mirror"):
        return "gold_" + grade
    if grade == "A" and row["version_gate"] == "no_checkable_matches" and not int(row["with_length"]):
        return "unverified_version"
    return "not_admitted"


def hansen(sp: str, overview: dict) -> dict:
    gym = sp == GB
    sheet, key, seq = (9, "D", "E") if gym else (8, "C", "D")
    entries = [(r[key].strip(), r["A"].strip(), r[seq].strip().upper().removesuffix("*"))
               for _, r in v.sheet(v.H2, sheet)[2:]
               if r["B"].replace("_", " ").split(" (")[0].strip() == sp]
    if gym:
        files = [RAW / "Gbi.pep"]
        rule = "PGDD check only: strip fixed Gbi_ prefix"
        scope = "Forman 2022 Results and Supplementary Method 1 (genome plus transcriptomes). Hansen Overview A20, Gymnosperm."
        version = "GigaDB 100613 HiC not obtained. PGDD Gbi alternative only."
    else:
        prefix = "Azolla_filiculoides" if sp == AZ else "Salvinia_cucullata"
        files = sorted(RAW.glob(prefix + ".protein.*confidence_v1.1.fasta"))
        assert len(files) == 2
        rule = "verbatim ID/Source field, outer whitespace only"
        scope = "Hansen Overview A17/A31, Fern. Thodberg 2021 preprint Methods lines 558-565."
        version = "FernBase v1.1 high + low confidence. " + (
            "No explicit release in source." if sp == AZ else "Sacu_v1.1 identifiers.")
    # Keep mixed source fields, scaffolds and coordinates in the denominator. No ID rescue.
    keys = {key for key, _, _ in entries if key}
    labels = Counter()
    proteins = {}
    for file in files:
        with file.open() as stream:
            labels.update(line[1:].split()[0].removeprefix("Gbi_") for line in stream if line.startswith(">"))
        for label, protein in v.helpers.read_fa(file).items():
            ident = label.removeprefix("Gbi_")
            if ident in keys:
                proteins[ident] = protein.upper().removesuffix("*")
    matched = [(key, name, sequence, proteins[key]) for key, name, sequence in entries if labels[key] == 1]
    count = len({k for k, *_ in matched})
    hashes = sum(digest(a) == digest(b) for _, _, a, b in matched)
    equal = sum(len(a) == len(b) for _, _, a, b in matched)
    genes = {key for key, name, _, protein in matched if len(protein) >= 400 and
             re.fullmatch(f"({v.FULL})(?: = old (.+)|([ _]ortholog))?", name)}
    # The Sacu_v1.1 prefix identifies the release, but the paper does not specify the files.
    version_gate = "unavailable" if not matched else (
        "validated_mirror" if hashes * 100 >= 95 * len(matched) else "below_95")
    return dict(species=sp, code="", order="", major_clade="", genome_wide="pass", survey_location=scope,
                naming_grade="A2", naming_location="Hansen 2021 Supplemental Data 2 Overview A2 and A9",
                naming_quote=overview[2]["A"] + " | " + overview[9]["A"], table=str(v.H2),
                protein=" | ".join(map(str, files)), id_rule=rule, table_rows=len(entries), ids=len(keys),
                unique_matches=count, ambiguous=sum(labels[k] > 1 for k in keys), percent=f"{100*count/len(keys):.2f}",
                id_gate="pass" if 10*count >= 9*len(keys) else "fail", matched_rows=len(matched),
                with_length=len(matched), length_equal=equal if matched else "", sha256_equal=hashes if matched else "",
                version_status=version, version_unconfirmed=1, version_gate=version_gate,
                qualifying_genes=len(genes) if matched else "", gene_gate="pass" if len(genes)>=50 else
                "fail" if matched else "unavailable", pfam_pass="", pfam_fail="")


def citrus() -> dict:
    rows = v.read(v.CIT / "records.tsv")
    table = v.sheet(v.S1, 1, "supplemental Tables S1-S6.xlsx")[3:]
    labels = Counter(line[1:].split()[0] for line in v.PEP.open() if line.startswith(">"))
    proteins = v.helpers.read_fa(v.PEP)
    original = {r["id"]: r for r in rows}
    ids = {r["G"] for _, r in table}
    assert ids == set(original) and len(ids) == len(table)
    matched = [r for _, r in table if labels[r["G"]] == 1]
    equal = 0
    genes = set()
    for r in matched:
        seq = proteins[r["G"]].removesuffix("*")
        frozen = original[r["G"]]
        assert frozen["sha256"] == digest(seq) and frozen["name"] == r["I"] and frozen["gene_id"] == r["A"]
        equal += len(seq) == int(r["P"])
        if len(seq) >= 400 and FULL.fullmatch(r["I"]):
            genes.add(r["A"])
    quote = "We greatly thank Dr David R Nelson, University of Tennessee Health Science Center, for the expert help in systematically naming the CYP genes in citrus."
    xml = ET.parse(v.CIT / "PMC9930397.1.xml")
    assert any(quote in " ".join("".join(sec.itertext()).split())
               for sec in xml.iter("sec") if sec.findtext("title") == "Acknowledgments")
    n = len(matched)
    return dict(species=CC, code="citrus", order="", major_clade="", genome_wide="pass",
                survey_location="PMC9930397 Abstract and Results, 301 genes, Table S1",
                naming_grade="insufficient", naming_location="PMC9930397 Acknowledgments", naming_quote=quote,
                table=str(v.S1), protein=str(v.PEP), id_rule="verbatim", table_rows=len(table), ids=len(ids),
                unique_matches=n, ambiguous=sum(labels[k]>1 for k in ids), percent=f"{100*n/len(ids):.2f}",
                id_gate="pass" if 10*n>=9*len(ids) else "fail", matched_rows=n, with_length=n,
                length_equal=equal, sha256_equal="", version_status="Citrus Genome Database v1.0 mirror of Phytozome",
                version_unconfirmed=1, version_gate="validated_mirror" if n and equal*100>=95*n else "below_95",
                qualifying_genes=len(genes), gene_gate="pass" if len(genes)>=50 else "fail",
                pfam_pass=sum(r["pfam_ga"]=="pass" for r in rows), pfam_fail=sum(r["pfam_ga"]=="fail" for r in rows))


def main() -> None:
    ref = v.read(v.REF / "records.tsv")
    by_species = defaultdict(list)
    for record in ref:
        by_species[record["species"]].append(record["id"])
    overview = dict(v.sheet(v.H2, 1))
    assert "David R. Nelson" in overview[2]["A"] and "named cytochrome P450 sequences" in overview[9]["A"]
    assert "FernBase" in overview[17]["A"] and "100613" in overview[20]["A"]
    for f in (v.S1, v.PEP, v.CIT / "PMC9930397.1.xml", BASE / "azolla.xml"):
        assert v.b.sha256(f) == v.MANIFEST[f.resolve()]["sha256"]
    taxa = {r["species"]: r for path in (v.REF, v.CIT) for r in v.read(path / "taxonomy.tsv")}
    fix, = v.read(v.REF / "species_label_fixes.tsv")
    ncbi = ET.parse(BASE / "azolla.xml").find("Taxon")
    assert fix["original"] == AZ and fix["proposed"] == ncbi.findtext("ScientificName")
    assert fix["taxid"] == ncbi.findtext("TaxId") and "Polypodiopsida" in ncbi.findtext("Lineage")
    taxa[AZ] = dict(order=ncbi.findtext("LineageEx/Taxon[Rank='order']/ScientificName"), major_clade="Polypodiopsida")
    rows = [hansen(sp, overview) for sp in (GB, SC, AZ)] + [citrus()]
    keys = list(rows[0])
    for previous in v.read(OUT / "admission.tsv"):
        row = {k: previous.get(k, "") for k in keys}
        row.update(table_rows=row["ids"], matched_rows=row["unique_matches"], major_clade=CLADES[row["order"]],
                   version_status=previous["version_gate"])
        if previous["code"]:
            row["version_status"] = v.read(EXTERNAL / previous["code"] / "records.tsv")[0]["assembly_version"]
        rows.append(row)
    overlaps = []
    for r in rows:
        sp = r["species"]
        if sp in taxa:
            r.update(order=taxa[sp]["order"], major_clade=taxa[sp]["major_clade"])
        assert r["order"] and r["major_clade"]
        ids = by_species[sp]
        r.update(taxon_label=fix["proposed"] if sp == AZ else sp,
                 naming_gate="pass" if r["naming_grade"] in ("A", "A2", "B") else "fail",
                 version_checked=int(r["version_gate"] in ("exact", "validated_mirror", "below_95")),
                 also_in_reference=int(bool(ids)), ref_records=len(ids), stratum=stratum(r))
        overlaps.extend(dict(species=sp, code=r["code"], reference_id=k) for k in ids)
    assert len(rows) == len({r["species"] for r in rows})
    assert {r["code"] for r in rows if r["code"]} == {f.parent.name for f in EXTERNAL.glob("*/records.tsv")}
    v.write(EXTERNAL / "tiers.tsv", rows)
    v.write(OUT / "also_in_reference.tsv", overlaps)


if __name__ == "__main__":
    main()
