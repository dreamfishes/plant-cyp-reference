"""Exact accession joins, version validation and external-only release."""
import gzip
import hashlib
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

import build_ref_v2 as v

BASE = v.b.RAW / "exp06"
RAW = BASE / "v21"
OUT = Path("data/checks/surveys")
EXTERNAL = v.CIT.parent
FULL = re.compile(r"CYP\d+[A-Z]+\d+[ab]?(?:[vV]\d+[ab]?)?(?:_\w+)?")
MP = "Marchantia polymorpha"
OS = "Oryza sativa"
TA = "Triticum aestivum"
ZM = "Zea mays"
MT = "Medicago truncatula"
AC = "Aesculus chinensis"
CB = "Conyza bonariensis"
CS = "Conyza sumatrensis"
AE = "Aegilops tauschii"


@dataclass(frozen=True)
class Entry:
    key: str
    gene: str
    raw: str
    cell: str
    length: int | None = None
    digest: str = ""

    @property
    def name(self) -> str:
        return re.sub(r"^(Ta|Zm|Mp)(?=CYP)", "", self.raw)


def digest(seq: str) -> str:
    return hashlib.sha256(seq.encode("ascii")).hexdigest()


def pdf_text(file: Path, member: str = "") -> str:
    with tempfile.TemporaryDirectory(dir="work") as tmp:
        if member:
            with ZipFile(file) as z:
                file = Path(tmp) / "source.pdf"
                file.write_bytes(z.read(member))
        dest = Path(tmp) / "table.txt"
        subprocess.run(["lit", "parse", str(file), "--no-ocr", "--format",
                        "text" if member else "markdown", "-o", str(dest)],
                       check=True, stdout=subprocess.DEVNULL)
        return dest.read_text()


def tables(checks: dict) -> dict:
    result = {}
    for sp, r in checks.items():
        file = Path(r["table"])
        if sp in (TA, ZM):
            pep, length = ("C", "D") if sp == TA else ("D", "E")
            data = [Entry(row[pep], row["B"], row["A"], f'{r["column"]}{i}', int(row[length]))
                    for i, row in v.sheet(file, 1)[8:]]
        elif sp == AC:
            data = [Entry(row["A"], row["A"], row["B"], f"Data 2 A{i}")
                    for i, row in v.sheet(file, 1)[2:]]
        elif sp in (CB, CS):
            key, name = ("D", "E") if sp == CB else ("B", "C")
            data = [Entry(row[key], row[key], row[name], f"S6 {key}{i}")
                    for i, row in v.sheet(file, 6, "Conyza_supplementary_material_GBE_R1.xlsx")[3:] if row[key]]
        elif sp == MT:
            text = pdf_text(file, "Supporting information 20210820.pdf").split("Table S2.")[0]
            data = []
            for i, line in enumerate(text.splitlines(), 1):
                if "Medtr" not in line:
                    continue
                key = re.search(r"Medtr[\w.]+", line)[0]
                m = re.search(r"(CYP\S+)\s+Medtr\S+\s+\d+\.\.\d+\s+(\d+)\s", line)
                assert bool(m) == (".." in line)
                data.append(Entry(key, key, m[1] if m else "", f"S1 text L{i}", int(m[2]) if m else None))
            assert sum(e.length is not None for e in data) == 346
        else:
            assert sp == AE
            data = [Entry(row["I"], row["I"], row["O"], f"S1 tab8 I{i}")
                    for i, row in v.sheet(file, 8) if row["I"].startswith("chr")]
        assert len(data) == int(r["ids"])
        result[sp] = (file, data)
    file = RAW / "12864_2017_4425_MOESM1_ESM.pdf"
    lines = pdf_text(file).splitlines()
    assert "Protein ID" in lines[0].split("|")[4] and "AA full length" in lines[0].split("|")[7]
    data = []
    for i, line in enumerate(lines[2:], 3):
        c = [s.strip() for s in line.split("|")]
        assert re.fullmatch(r"LOC_Os\d+g\d+\.\d+", c[4]) and c[4].split(".")[0] == c[2]
        data.append(Entry(c[4], c[2], c[1], f"S1 Protein ID row {i-2}", int(c[7])))
    result[OS] = (file, data)
    file = RAW / "pone.0273594.s010.txt"
    # S1 Text is the paper's untrimmed FASTA alignment. Only remove alignment gaps.
    data = []
    for block in file.read_text().split(">")[1:]:
        label, *lines = block.splitlines()
        if "_MpCYP" not in label:
            continue
        key, name = label.strip().split("_")
        assert re.fullmatch(r"(Mp\d+g\d+|Mapoly\d+s\d+)\.\d+", key)
        seq = "".join(lines).replace("-", "")
        assert re.fullmatch("[A-Z]+", seq)
        data.append(Entry(key, key.split(".")[0], name, "S1 Text >" + label.strip(), len(seq), digest(seq)))
    result[MP] = (file, data)
    return result


def normalize(key: str, prefix: str, suffix: str) -> str:
    return key.removeprefix(prefix).removesuffix(suffix)


def join(data: list[Entry], file: Path, prefix: str, suffix: str) -> dict:
    wanted = {normalize(e.key, prefix, suffix): e.key for e in data}
    assert len(wanted) == len(data) and "" not in wanted
    hits = defaultdict(list)
    with (gzip.open if file.suffix == ".gz" else open)(file, "rt") as stream:
        key = None
        for line in stream:
            if line.startswith(">"):
                label = line[1:].split()[0]
                key = wanted.get(normalize(label, prefix, suffix))
                if key:
                    hits[key].append([label, ""])
            elif key:
                hits[key][-1][1] += line.strip()
    return hits


def freeze(sp: str, code: str, table: Path, protein: Path, audit: dict,
           matches: list, source: str, assembly: str, year: str) -> list[dict]:
    rows = []
    metadata = v.MANIFEST[table.resolve()]
    companion = v.MANIFEST[protein.resolve()]
    for entry, accession, seq in matches:
        name = entry.name
        family = re.match(r"CYP\d+", name)[0]
        clan, origin = v.CLANS.get(family, ("", ""))
        flags = ["external_only"]
        if re.match(r"CYP\d+[A-Z]+\d+P", name):
            flags.append("source_pseudogene")
        elif not FULL.fullmatch(name):
            flags.append("member_pattern_unmatched" if entry.length is None else "non_single_member")
        if entry.length is not None and len(seq) != entry.length:
            flags.append("source_length_mismatch")
        if entry.digest and entry.digest != digest(seq):
            flags.append("source_sha256_mismatch")
        if "X" in seq:
            flags.append("nonstd_residue")
        # The reference importer would drop an internal stop. Preserve the external record.
        assert re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWYX*]+", seq)
        if "*" in seq:
            flags.append("internal_stop")
        details = f"source_length={entry.length}" if entry.length is not None else f"source_id={entry.key}"
        if entry.digest:
            details += f" | source_ungapped_sha256={entry.digest}"
        rows.append(dict(id=accession, species=sp, taxon_group="liverwort" if sp == MP else "angiosperm",
                         tier="", name=name, source_name=entry.raw, family=family,
                         subfamily=re.match(r"CYP\d+[A-Z]+", name)[0], clan=clan, clan_source=origin,
                         length=len(seq), sha256=digest(seq), flags=",".join(flags), source_file=str(table),
                         source_record=entry.cell, source_url=metadata["source_url"], source_date=year,
                         download_date=metadata["download_date"], assembly_version=assembly,
                         naming_authority=f"PMC{source} {audit['naming_location']} | {audit['naming_quote']}",
                         alternative_names="", accession=accession, gene_id=entry.gene, source_details=details,
                         companion_file=str(protein), companion_url=companion["source_url"], source=code,
                         pfam_ga="", seq=seq))
        rows[-1].update({k: audit[k] for k in ("naming_grade", "id_rule", "version_unconfirmed", "also_in_reference")})
        if entry.length is None:
            rows[-1]["version_checked"] = 0
    assert len(rows) == len(matches)
    v.freeze(rows, EXTERNAL / code)
    return rows


def duplicate_counts(groups: dict) -> None:
    counts = {key: Counter(r["sha256"] for r in rows) for key, rows in groups.items()}
    rows = []
    for a, x in counts.items():
        if a in ("reference", "citrus"):
            continue
        within = [n for n in x.values() if n > 1]
        rows.append(dict(left=a, right=a, hashes=len(within), pairs=sum(n*(n-1)//2 for n in within)))
    for a, b in combinations(counts, 2):
        if (a, b) == ("reference", "citrus"):
            continue
        x, y = counts[a], counts[b]
        shared = x.keys() & y.keys()
        rows.append(dict(left=a, right=b, hashes=len(shared), pairs=sum(x[h]*y[h] for h in shared)))
    v.write(OUT / "duplicates.tsv", rows)


def rebuild(rows: list[dict], checks: dict, ref: list[dict]) -> None:
    data = tables(checks)
    v.evidence()
    assert v.b.sha256(v.b.RAW / "PF00067.hmm") == v.MANIFEST[(v.b.RAW / "PF00067.hmm").resolve()]["sha256"]
    groups = {"reference": ref, "citrus": v.read(v.CIT / "records.tsv")}
    audits = []
    extra = {
        TA: ("Acknowledgments", "We thank David R. Nelson for his advice in the nomenclature of wheat and maize cytochrome P450 genes."),
        MP: ("Published author response, Results lines 204-205", "Response: This is because they were named for this paper by Dr David Nelson who developed the naming system for cytochrome P450s."),
        OS: ("Sequence retrieval and identification of OsCYP450", "To obtain official nomenclature for each OsCYP gene, we submitted all OsCYP protein sequences to a P450 nomenclature committee (David Nelson: [email removed])."),
    }
    extra[ZM] = extra[TA]
    paper = {TA: "7052972", ZM: "7052972", MP: "9937507", OS: "5764023", AC: "10576086",
             CB: "12008746", CS: "12008746", MT: "8467197", AE: "8664484"}
    releases = {TA: ("wheat", "TGACv1.32", "2020"), ZM: ("maize", "AGPv4.36", "2020"),
                OS: ("rice", "MSU/TIGR RGAP Release 7", "2018"),
                MP: ("marchantia", "MarpolBase MpTak1v5.1_r1 (version unconfirmed)", "2023"),
                AC: ("aesculus", "PGDD Aesch (version unconfirmed)", "2023"),
                CB: ("conyza_bonariensis", "PGDD EbonIWGC (version unconfirmed)", "2025")}
    mirrors = {MT: RAW / "mt4v2.faa.gz", MP: RAW / "MpTak1v5.1_r1.protein.fasta", OS: RAW / "all.pep"}
    rules = {AC: ("Aesch_", ".1"), CB: ("EbonIWGC_", "-mRNA-1"),
             MT: ("medtr.A17_HM341.gnm4.ann2.", ".1")}
    scope = {AC: "Supplementary Data 2 title", CB: "Results, genome inventory and S6",
             CS: "Results, genome inventory and S6", MP: "Results, Table 1 and S1 Text",
             TA: "Abstract and Methods, Table S1", ZM: "Abstract and Methods, Table S2",
             OS: "Results, 326 genes and S1", MT: "Discussion 3.1 and S1", AE: "Aet v5.0, 552 genes"}
    reasons = {
        AC: "PGDD mirror. Supplementary Data 2 has coordinates and expression only, no protein lengths or sequences.",
        CB: "PGDD mirror. S6 gives names and gene IDs, no individual lengths or sequences.",
        CS: "No public release proteome obtained. IWGC 403, no protein file at GCA_047495845.1. S6 lacks lengths or sequences.",
        MT: "Homepage retrieval and acknowledgment only, no explicit submission or final check. Mt4.0v2 also fails length validation.",
        AE: "Nelson tab and manual annotation only. Coordinate labels cannot be joined to RefSeq protein IDs by fixed affixes.",
        TA: "Submitted and acknowledged. Exact TGACv1.32. All protein rows retained.",
        ZM: "Submitted and acknowledged. Exact AGPv4.36. S2 E52 length discrepancy retained.",
        MP: "Published author response confirms Nelson naming. S1 Text headers and ungapped sequences validate MpTak1v5.1_r1. Exclude same-species reference IDs.",
        OS: "Nelson supplied the names. S1 protein IDs and lengths match MSU Release 7. Exclude same-species reference IDs.",
    }
    for row in rows:
        sp = row["species"]
        for field in ("status", "gate", "evidence", "version", "table_ids", "exact", "full_named_genes_ge400"):
            row[field + "_v20"] = row[field]
        if paper.get(sp) != row["source"]:
            if row["gate"] == "reference":
                row["gate"] = "same_source_or_insufficient_evidence"
                row["evidence"] = {
                    "9937507": "Nelson confirmation covers Marchantia only.",
                    "3166216": "PMC3166216 reports a P450 count. Coauthorship alone does not establish name assignment.",
                    "9436924": "CYPome analysis credited to D.R.N., only 15 GenBank records linked in the collected records. No independent qualifying table established.",
                    "5572210": "Transcriptome, not genome-wide.",
                }.get(row["source"], "Same reference source or name list only. No separate qualifying genome-wide name-to-ID table established.")
            continue
        table, entries = data[sp]
        if sp == OS:
            row.update(location="Acknowledgements", quote="We thank David Nelson for providing OsCYPs names for our identified superfamily members, and are grateful to the providers who submitted microarray and RNA-seq data to the public expression databases, which can be freely applied.")
        claims = [(row["location"], row["quote"])]
        if sp in extra:
            claims.append(extra[sp])
        text = " ".join("".join(ET.parse(row["file"]).getroot().itertext()).split())
        for _, sentence in claims:
            assert sentence in text, (sp, sentence)
        grade = "B" if sp in (TA, ZM) else "insufficient" if sp in (MT, AE) else "A"
        prefix, suffix = rules.get(sp, ("", ""))
        rule = f"strip fixed {prefix} prefix and {suffix} suffix on both sides" if prefix else "verbatim"
        path = mirrors.get(sp) or checks[sp]["protein"]
        protein = Path(path) if path else None
        hits = join(entries, protein, prefix, suffix) if protein else {}
        matches = [(e, hits[e.key][0][0], hits[e.key][0][1].removesuffix("*"))
                   for e in entries if len(hits.get(e.key, [])) == 1]
        n = len(matches)
        ids_ok = n*10 >= len(entries)*9
        lengths = sum(len(seq) == e.length for e, _, seq in matches if e.length is not None)
        hashes = sum(e.digest == digest(seq) for e, _, seq in matches if e.digest)
        measurable = sum(e.length is not None for e, _, _ in matches)
        confirmed = sp in (TA, ZM, OS)
        # Use the stricter hash check when the paper provides actual sequences.
        agreement = hashes if sp == MP else lengths
        version_ok = confirmed or (measurable > 0 and agreement*100 >= n*95)
        genes = len({e.gene for e, _, seq in matches if FULL.fullmatch(e.name) and len(seq) >= 400})
        admitted = grade in ("A", "B") and ids_ok and version_ok and genes >= 50
        overlap = int(row["ref_records"]) > 0
        audit = dict(species=sp, order="Marchantiales" if sp == MP else row["order_or_group"],
                     pmcid=paper[sp], genome_wide="pass", survey_location=scope[sp], naming_grade=grade,
                     naming_location=" | ".join(x[0] for x in claims), naming_quote=" | ".join(x[1] for x in claims),
                     id_rule=rule if protein else "", table=str(table), protein=str(protein or ""),
                     ids=len(entries), unique_matches=n if protein else "",
                     ambiguous=sum(len(x)>1 for x in hits.values()) if protein else "",
                     percent=f"{100*n/len(entries):.2f}" if protein else "",
                     id_gate="pass" if ids_ok else "fail" if protein else "unavailable",
                     version_unconfirmed=int(not confirmed) if protein else "",
                     with_length=measurable if protein else "", length_equal=lengths if measurable else "",
                     sha256_equal=hashes if sp == MP else "",
                     version_gate="exact" if confirmed else "validated_mirror" if version_ok else
                     "unavailable" if not protein else "below_95" if measurable else "no_checkable_matches",
                     qualifying_genes=genes if n else "", gene_gate="pass" if genes >= 50 else "fail" if n else "unavailable",
                     also_in_reference=int(overlap), ref_records=row["ref_records"],
                     status="admitted" if admitted else "not_admitted", code="", pfam_pass="", pfam_fail="",
                     reason=reasons[sp])
        unchecked = grade == "A" and ids_ok and genes >= 50 and not confirmed and not measurable
        if admitted or unchecked:
            code, assembly, year = releases[sp]
            with tempfile.TemporaryDirectory(dir="work") as tmp:
                v.WORK = Path(tmp)
                frozen = freeze(sp, code, table, protein, audit, matches, row["source"], assembly, year)
            groups[code] = frozen
            passed = sum(r["pfam_ga"] == "pass" for r in frozen)
            audit.update(code=code, pfam_pass=passed, pfam_fail=n-passed)
        audits.append(audit)
        row.update(status=audit["status"], gate="pass" if admitted else
                   "authority_and_version" if sp == MT else "authority_and_id" if sp == AE else
                   "protein_file" if not protein else "version", evidence=reasons[sp],
                   table_ids=len(entries), exact=sum(e.key == label for e, label, _ in matches) if protein else "",
                   version=audit["version_gate"], full_named_genes_ge400=audit["qualifying_genes"])
        row.update({"v21_" + k: value for k, value in audit.items() if k not in ("species", "pmcid", "status")})
    assert len(audits) == len(paper)
    for row in rows:
        row["rule_version"] = "2.1"
    v.write(EXTERNAL / "candidates.tsv", rows)
    v.write(OUT / "admission.tsv", audits)
    duplicate_counts(groups)
