"""Check names and eligibility, offline. Read the frozen records and public snapshots only."""
import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import parse_qs, urlparse

sys.path[:0] = [str(Path(__file__).resolve().parents[2]/d) for d in ('not_runnable/data_building', 'rebuild_sequences', 'methods')]
import build_ref_v2 as v

RAW = v.b.RAW / "exp05"
OUT = Path("data/checks/names")
v.b.TXT = Path("work/names")
CLADES = ("rosids", "asterids", "eudicotyledons", "Liliopsida", "Mesangiospermae", "Magnoliopsida",
          "Acrogymnospermae", "Polypodiopsida", "Lycopodiopsida", "Bryophyta",
          "Marchantiophyta", "Anthocerotophyta")


def check_raw() -> None:
    paths = {p for p, m in v.MANIFEST.items() if m["file"].startswith("exp05/")}
    assert paths == {p.resolve() for p in RAW.rglob("*") if p.is_file()}
    for p in paths | {f.resolve() for f in (v.H1, v.H2, v.FIG, v.RAW / "ath_compare.html")}:
        assert v.b.sha256(p) == v.MANIFEST[p]["sha256"], p
    for _, _, _, path, *_ in v.b.SPECIES:
        p = v.b.RAW / path
        assert v.b.sha256(p) == v.MANIFEST[p.resolve()]["sha256"], p


def taxonomy(labels: set[str]) -> dict:
    searches, taxa, paths = {}, {}, {}
    for p in sorted((RAW / "ncbi").glob("search*.json")):
        term = parse_qs(urlparse(v.MANIFEST[p.resolve()]["source_url"]).query)["term"][0]
        query = re.findall(r'"([^"]+)"\[All Names\]', term)
        result = json.loads(p.read_text())["esearchresult"]
        ids = set(result["idlist"])
        assert len(ids) == int(result["count"]) and not result.get("error")
        for sp in query:
            assert sp not in searches
            searches[sp] = (p, ids)
        if ids - taxa.keys():
            xml = p.with_name(p.name.replace("search", "taxa")).with_suffix(".xml")
            batch = {t.findtext("TaxId"): t for t in ET.parse(xml).findall("Taxon")}
            assert batch.keys() == ids - taxa.keys()
            taxa.update(batch)
            paths.update(dict.fromkeys(batch, xml))
    assert labels == searches.keys()
    result = {}
    for sp, (p, ids) in searches.items():
        matches, misspelled = [], False
        for key in sorted(ids):
            t = taxa[key]
            names = [e.text for e in t.findall("OtherNames/*") if e.tag in ("Synonym", "EquivalentName")]
            if sp == t.findtext("ScientificName") or sp in names:
                matches.append(key)
            if any(n.findtext("ClassCDE") == "misspelling" and n.findtext("DispName") == sp
                   for n in t.findall("OtherNames/Name")):
                misspelled = True
        status = "ambiguous" if matches else "misspelling" if misspelled else "unresolved"
        key = matches[0] if len(matches) == 1 else ""
        rank = accepted = family = order = clade = lineage = ""
        if key:
            t = taxa[key]
            rank, accepted = t.findtext("Rank"), t.findtext("ScientificName")
            ancestors = t.findall("LineageEx/Taxon")
            ranks = {a.findtext("Rank"): a.findtext("ScientificName") for a in ancestors}
            lineage = t.findtext("Lineage")
            family, order = ranks["family"], ranks["order"]
            clade = next(c for c in CLADES if c in lineage.split("; "))
            status = "non_species" if rank != "species" else "exact" if accepted == sp else "synonym"
        result[sp] = dict(species=sp, resolved=int(status in ("exact", "synonym")), status=status,
                          taxid=key, scientific_name=accepted, rank=rank, family=family, order=order,
                          major_clade=clade, search=str(p), response=str(paths[key]) if key else
                          "|".join(sorted({str(paths[i]) for i in ids})), lineage=lineage)
    return result


# Scope of the naming source, independent of how many sequences were kept.
SCOPE = {
    "Picea glauca": ("mixed_genome", "Hansen3 Overview A21, Warren 2015 doi:10.1111/tpj.12886 PG29 P450 inventory + transcripts"),
    "Ginkgo biloba": ("mixed_genome", "Hansen3 Overview A20, Forman PMC9436924.1 genome + transcriptome CYPome, accession subset"),
    "Citrus clementina": ("genome", "uhac283 genome v1.0, Table S1 (301 genes)"),
    "Pinus taeda": ("genome_subset", "Hansen3 Overview A23–24 genome source only"),
    "Salvinia cucullata": ("fern_genome", "Hansen3 Overview A17/A31 Sacu_v1.1, Thodberg 2021 FernBase survey lines 558–561"),
    "Azolla fuliculoides": ("fern_genome", "Hansen3 Overview A17/A31 Azfi, Thodberg 2021 FernBase survey lines 558–561, spelling unresolved"),
    "Pteridium aquilinum": ("transcriptome", "Hansen3 Overview A18"),
    "Callitropsis nootkatensis": ("transcriptome", "Hansen3 Overview A19"),
    "Taxus chinensis": ("transcriptome", "Hansen3 Overview A22 + Liao"),
    "Polypodium aureum": ("transcriptome", "Hansen3 Fern C, TRINITY transcript identifiers"),
}


def species_sets(rows: list[dict], tax: dict) -> list[dict]:
    output = []
    for sp, items in sorted(v.by(rows, "species").items()):
        sources = Counter(r["source"] for r in items)
        nelson = next((r for r in items if r["source"].startswith("Nelson_")), None)
        samples = sum(bool(re.search(r"\b[A-Z]{4}-\d{5,}", r["source_details"])) for r in items)
        if nelson:
            scope, evidence = "genome", nelson["source_file"] + " (Nelson per-species inventory)"
        elif sp in SCOPE:
            scope, evidence = SCOPE[sp]
        elif samples:
            scope, evidence = "transcriptome/scattered", "Hansen3 Overview A12, 1KP-style sample IDs"
        else:
            scope, evidence = "scattered", "Named entries only, no genome-wide claim established"
        flags = {f for r in items for f in r["flags"].split(",")} & {"ambiguous_1kp_taxon", "source_spelling"}
        tax[sp]["source_warnings"] = ",".join(sorted(flags))
        output.append(dict(species=sp, taxon_group=items[0]["taxon_group"], records=len(items),
                           source=" | ".join(f"{k} ({n})" for k, n in sorted(sources.items())),
                           genome_wide=int(scope in ("genome", "mixed_genome", "fern_genome")), scope=scope,
                           evidence=evidence, sample_id_records=samples, source_warnings=tax[sp]["source_warnings"]))
    return output


def provenance(rows: list[dict]) -> None:
    results = []
    for code, path, mode in (("Ath", v.RAW / "ath_compare.html", "doc"),
                             ("Osa", RAW / "nelson/japonicaseqs.html", "html")):
        raw = list(v.b.records(v.b.text_of(path, mode)))
        strict, normalized = defaultdict(list), defaultdict(list)
        for i, item in enumerate(raw, 1):
            seq = "".join(item["seq"]).removesuffix("*")
            if seq:
                strict[hashlib.sha256(seq.encode()).hexdigest()].append(str(i))
                clean = v.b.AA.sub("X", seq.replace("*", ""))
                normalized[hashlib.sha256(clean.encode()).hexdigest()].append(str(i))
        for r in rows:
            if r["source"] == "Nelson_" + code:
                results.append(dict(id=r["id"], file=str(path), headers=len(raw),
                                    strict_headers=",".join(strict[r["sha256"]]),
                                    normalized_headers=",".join(normalized[r["sha256"]]),
                                    only_landing_flag=int(r["flags"] == "landing_page_only" and r["pfam_ga"] == "pass")))
    v.write(OUT / "provenance.tsv", results)


def atlas_page(family: str, text: str) -> list[dict]:
    version = re.findall(r"P450 atlas ver\. ([\d.]+)<", text)
    assert version == ["1.3.1"], (family, version)
    info = re.search(rf"{family} family contains (\d+) subfamil\w+ and (\d+) sequences? "
                     r"\((\d+) unique\) in (\d+) ortholog groups?", text)
    table = text.split('id="family_table"')[1].split("</table>")[0]
    assert info and "no. of members" in table
    records = []
    body = table.split("<tbody>")[1].split("</tbody>")[0]
    for row in re.findall(r"<tr[^>]*>(.*?)</tr>", body, re.S):
        sub, count, distinct, total = [re.sub("<[^>]+>", "", s).strip()
                                       for s in re.findall(r"<td[^>]*>(.*?)</td>", row, re.S)]
        assert re.fullmatch(family + "[A-Z]+", sub), sub
        records.append(dict(family=family, subfamily=sub, members=int(count), distinct=int(distinct),
                            sequences=int(total), version=version[0], file=f"exp05/atlas/{family[3:]}.html"))
    assert len(set(x["subfamily"] for x in records)) == len(records)
    assert list(map(int, info.groups())) == [len(records)] + [
        sum(x[k] for x in records) for k in ("sequences", "distinct", "members")], family
    return records


def atlas(families: set[str]) -> dict:
    index = {}
    pages = []
    for family in sorted(families):
        path = RAW / "atlas" / (family[3:] + ".html")
        assert v.MANIFEST[path.resolve()]["source_url"] == "https://p450atlas.org/subfamilies:" + family[3:]
        entries = atlas_page(family, path.read_text())
        pages.append(dict(family=family, subfamilies=len(entries), version="1.3.1", file=str(path)))
        for entry in entries:
            index[family, entry["subfamily"]] = entry
    v.write(OUT / "pages.tsv", pages)
    v.write(OUT / "atlas.tsv", list(index.values()))
    return index


def source_hints() -> dict:
    # Retain the original expression (including X and direction); "=" alone is weaker than "old".
    hints = defaultdict(list)

    def scan(label: str, note: str, source: str) -> None:
        if not re.search(r"=|old|formerly", note, re.I):
            return
        species = re.search(r"\b([A-Z][a-z]+ [a-z-]+)\b", label.replace("_", " "))
        names = re.findall(r"\b(CYP\d+[A-Z]+\d+[a-z]?(?:v\d+)?)X?\b", note)
        if species and len(names) >= 2:
            for name in set(names):
                if name + "X" in note or (name != names[0] and names[0] + "X" not in note):
                    hints[species[1], name].append(f"{source} {note.strip()}")

    for n in range(5, 15):
        for i, row in v.sheet(v.FIG, n):
            scan(row["B"], row["A"], f"Figshare 26976037.v1 sheet{n}!A{i}")
    for n in v.GROUPS:
        col, label = {5: "JE", 6: "HE"}.get(n, "AB")
        for i, row in v.sheet(v.H2, n):
            scan(row[label], row[col], f"Hansen3 {v.SHEETS[n]}!{col}{i}")
    for code, species, _, path, mode, *_ in v.b.SPECIES:
        for i, line in enumerate(v.b.text_of(v.b.RAW / path, mode).splitlines(), 1):
            if re.search(r"CYP\d+[A-Z]+\d+\w*\s*(?:=\s*(?:old\s+)?|old\s+)CYP\d+", line):
                scan(v.PATENS if code == "Ppa" else species, line, f"{path} L{i}")
    return hints


def currency(rows: list[dict], index: dict, hints: dict) -> list[dict]:
    families = {family for family, _ in index}
    output = []
    for r in rows:
        fam, sub = r["family"], r["subfamily"]
        entry = index.get((fam, sub))
        status = ("family_absent" if fam not in families else "missing_subfamily" if not sub
                  else "subfamily_absent" if not entry else "listed")
        hint = []
        if status.endswith("_absent"):
            for key in dict.fromkeys([r["source_name"], r["name"]]):
                hint.extend(hints.get((r["species"], key), []))
        output.append(dict(id=r["id"], family=fam, subfamily=sub, family_in_atlas=int(fam in families),
                           subfamily_in_atlas=int(bool(entry)) if sub else "",
                           atlas_member_count=entry["members"] if entry else "", status=status,
                           source=r["source"], taxon_group=r["taxon_group"], hint=" | ".join(dict.fromkeys(hint))))
    return output


def summary(rows: list[dict]) -> list[dict]:
    output = []
    for field in ("source", "taxon_group"):
        for key, items in sorted(v.by(rows, field).items()):
            counts = Counter(r["status"] for r in items)
            output.append(dict(by=field, group=key, records=len(items), listed=counts["listed"],
                               family_absent=counts["family_absent"], subfamily_only_absent=counts["subfamily_absent"],
                               missing_subfamily=counts["missing_subfamily"], hints=sum(bool(r["hint"]) for r in items)))
    return output


def hansen_conflicts(rows: list[dict]) -> None:
    cols = defaultdict(list)
    for i, row in v.sheet(v.H1, 1):
        for k, value in row.items():
            if k not in {"A", "B", "C", "D", "E"} and (m := re.match(r"(?:CYP)?(\d+[A-Z]+)", value)):
                cols["CYP" + m[1]].append((row["A"], f"{k}{i}"))
    counts = Counter(x["subfamily"] for x in rows)
    output = [dict(subfamily=sub, families=" | ".join(f"{f} {cell}" for f, cell in cells), records=counts[sub])
              for sub, cells in sorted(cols.items()) if len({f for f, _ in cells}) > 1]
    v.write(OUT / "hansen_sheet1.tsv", output)


STEPS = ("short", "pfam_fail", "incomplete_name", "family_absent", "subfamily_absent",
         "internal_stop", "nonstd_gt1pct", "pseudogene", "clan_conflict", "foreign_species",
         "unresolved_taxon", "different_names", "duplicate")


def eligibility(rows: list[dict], names: list[dict], tax: dict, seqs: dict) -> list[dict]:
    assert len(rows) == len(names) == len(seqs)
    groups = defaultdict(list)
    result = []
    for r, a in zip(rows, names):
        uid = r["id"]
        seq = seqs[uid]
        assert uid == a["id"] and len(seq) == int(r["length"])
        assert hashlib.sha256(seq.encode()).hexdigest() == r["sha256"]
        flags = set(r["flags"].split(","))
        n = len(v.b.AA.findall(seq))
        t = tax[r["species"]]
        checks = (len(seq) < 400, r["pfam_ga"] != "pass",
                  not re.fullmatch(r"CYP\d+[A-Z]+\d+[a-z]?(?:v\d+)?", r["name"]),
                  not a["family_in_atlas"], not a["subfamily_in_atlas"],
                  "internal_stop" in flags or "*" in seq[:-1], 100 * n > len(seq),
                  "pseudogene" in flags, "clan_conflict" in flags,
                  bool(flags & {"foreign_species", "other_species"}), not t["resolved"])
        failures = [step for step, fail in zip(STEPS[:-2], checks, strict=True) if fail]
        rec = dict(id=uid, taxon_group=r["taxon_group"], tier=r["tier"], name=r["name"],
                   nonstandard=n, eligible=0, first_exclusion="", failures=failures, duplicate_of="",
                   ambiguous_1kp_taxon=int("ambiguous_1kp_taxon" in flags))
        result.append(rec)
        species = t["taxid"] if t["resolved"] else r["species"]
        groups[species, r["sha256"]].append(rec)
    for items in groups.values():
        if len({r["name"] for r in items}) > 1:
            for r in items:
                r["failures"].append("different_names")
        else:
            passing = sorted((r for r in items if not r["failures"]),
                             key=lambda r: (r["tier"] != "verified", r["id"]))
            for r in passing[1:]:
                r["failures"].append("duplicate")
                r["duplicate_of"] = passing[0]["id"]
    for r in result:
        r["eligible"] = int(not r["failures"])
        r["first_exclusion"] = next(iter(r["failures"]), "")
        r["failures"] = ",".join(r["failures"])
    return result


def flow(rows: list[dict]) -> list[dict]:
    output = []
    for key, items in sorted(v.by(rows, "taxon_group").items()) + [("all", rows)]:
        losses = Counter(r["first_exclusion"] for r in items)
        assert len(items) == sum(losses[k] for k in STEPS) + sum(r["eligible"] for r in items)
        output.append(dict(taxon_group=key, records=len(items), **{k: losses[k] for k in STEPS},
                           eligible=losses[""]))
    return output


def main() -> None:
    OUT.mkdir(exist_ok=True, parents=True)
    check_raw()
    ref, citrus = [v.read(d / "records.tsv") for d in (v.REF, v.CIT)]
    tax = taxonomy({r["species"] for r in ref + citrus})
    for folder, rows in ((v.REF, ref), (v.CIT, citrus)):
        sets = species_sets(rows, tax)
        v.write(folder / "taxonomy.tsv", [tax[s["species"]] for s in sets])
        v.write(folder / "species_sets.tsv", sets)
    provenance(ref)
    hansen_conflicts(ref)
    index = atlas({r["family"] for r in ref + citrus})
    hints = source_hints()
    results = {}
    for folder, rows in ((v.CIT, citrus), (v.REF, ref)):
        audit = currency(rows, index, hints)
        results[folder] = audit
        v.write(folder / "name_currency.tsv", audit)
        v.write(folder / "name_summary.tsv", summary(audit))
    eligible = eligibility(ref, results[v.REF], tax, v.helpers.read_fa(v.REF / "sequences.fa"))
    v.write(v.REF / "eligibility.tsv", eligible)
    v.write(OUT / "flow.tsv", flow(eligible))
    v.write(OUT / "tiers.tsv", [dict(tier=tier, eligible=sum(r["eligible"] for r in items),
                                    ineligible=sum(1 - r["eligible"] for r in items))
                               for tier, items in sorted(v.by(eligible, "tier").items())])


if __name__ == "__main__":
    main()
