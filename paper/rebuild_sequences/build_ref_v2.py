"""Collect the named records, offline. Run from paper/ with python3 -IB rebuild_sequences/build_ref_v2.py."""
import csv
import hashlib
import io
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

sys.path[:0] = [str(Path(__file__).resolve().parents[1]/d) for d in ('rebuild_sequences', 'methods')]
import build_ref as b
import helpers

RAW = b.RAW / "exp04"
REF = Path("data/named_records")
CIT = Path("data/external_test/citrus")
QC = Path("data/checks/collection")
WORK = Path("work/collection")
H2 = RAW / "hansen3.xlsx"
H1 = RAW / "hansen2.xlsx"
FIG = RAW / "rstb20230363_si_005.xlsx"
FANG = RAW / "evae240_supplementary_data.zip"
C716 = RAW / "ncomms14153-s2.xlsx"
S1 = CIT / "web_material_uhac283.zip"
PEP = CIT / "Cclementina_182_v1.0.protein.fa"
PATENS = "Physcomitrella patens"
GROUPS = {4: "moss", 5: "liverwort", 6: "hornwort", 7: "lycophyte", 8: "fern", 9: "gymnosperm"}
SHEETS = {4: "Moss", 5: "Liverworts", 6: "Hornworts", 7: "Lycophytes", 8: "Fern", 9: "Gymnosperm"}
FULL = r"CYP\d+[A-Z]+\d+[ab]?(?:v\d+)?"
DATA = []
FLOW = []
CLANS = {}
RENAMES = defaultdict(list)


def read(path: Path) -> list[dict]:
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path: Path, rows: list[dict]) -> None:
    with path.open("w") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


MANIFEST = {(b.RAW / r["file"]).resolve(): r for r in read(b.RAW / "MANIFEST.tsv")}


def sheet(path: Path, number: int, member: str = "") -> list[tuple[int, dict]]:
    """Read real row coordinates, including rich text. Never evaluate spreadsheet formulas."""
    if member:
        with ZipFile(path) as archive:
            data = io.BytesIO(archive.read(member))
    else:
        data = path
    with ZipFile(data) as z:
        strings = ["".join(t.text or "" for t in si.findall(".//{*}t"))
                   for si in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        rows = []
        for row in ET.fromstring(z.read(f"xl/worksheets/sheet{number}.xml")).findall(".//{*}row"):
            values = defaultdict(str)
            for c in row.findall("{*}c"):
                key = re.match("[A-Z]+", c.get("r"))[0]
                val = c.findtext("{*}v", "")
                if c.get("t") == "s":
                    val = strings[int(val)]
                if c.get("t") == "inlineStr":
                    val = "".join(t.text or "" for t in c.findall(".//{*}t"))
                values[key] = val
            rows.append((int(row.get("r")), values))
        return rows


def event(src: str, species: str, loc: str, reason: str) -> None:
    FLOW.append(dict(source=src, species=species, source_record=loc, result=reason))


def add(src: str, uid: str, sp: str, group: str, name: str, raw_name: str, seq: str,
        file: Path, loc: str, date: str, authority: str, accession: str = "", details: str = "",
        assembly: str = "", old: str = "", flags: str = "", other: Path | None = None,
        family: str = "", clan: str = "", clan_src: str = "", gene: str = "") -> None:
    seq = "".join(seq.split()).upper().removesuffix("*")
    if not re.fullmatch("[ACDEFGHIKLMNPQRSTVWYX]+", seq):
        event(src, sp, loc, "invalid_or_internal_stop")
        return
    if group != "external" and len(seq) < 400:
        event(src, sp, loc, "short_lt400")
        return
    if group != "external":
        if not seq.startswith("M"):
            flags += ",no_initial_M"
        if len(seq) < 430 or len(seq) > 600:
            flags += ",length_outlier"
        if "X" in seq and "nonstd_residue" not in flags:
            flags += ",nonstd_residue"
        if not accession:
            flags += ",no_stable_id"
        family = b.prep.fam(name)
        if not clan:
            clan, clan_src = CLANS.get(family, ("", ""))
        elif family in CLANS and clan != CLANS[family][0]:
            flags += ",clan_conflict"
        if (sp, name) in RENAMES:
            old = " | ".join(filter(None, [old, *RENAMES[sp, name]]))
            flags += ",later_name_note"
    meta = MANIFEST[file.resolve()]
    url = meta["source_url"]
    if not url.startswith("https:"):
        url = MANIFEST[(RAW / ("ath.html" if uid.startswith("Ath_") else "rice.html")).resolve()]["source_url"]
        flags += ",landing_page_only"
    sub = re.match(r"CYP\d+[A-Z]+", name)
    DATA.append(dict(id=uid, species=sp, taxon_group="angiosperm" if group == "external" else group,
                     tier="", name=name, source_name=raw_name, family=family, subfamily=sub[0] if sub else "",
                     clan=clan, clan_source=clan_src, length=len(seq), sha256=hashlib.sha256(seq.encode()).hexdigest(),
                     flags=flags.strip(","), source_file=str(file), source_record=loc, source_url=url,
                     source_date=date or "unknown", download_date=meta["download_date"], assembly_version=assembly,
                     naming_authority=authority, alternative_names=old, accession=accession, gene_id=gene,
                     source_details=details, companion_file=str(other or ""),
                     companion_url=MANIFEST[other.resolve()]["source_url"] if other else "",
                     source=src, pfam_ga="", seq=seq))
    event(src, sp, loc, "kept")


def evidence() -> None:
    for r in read(b.OUT / "clan_sources.tsv"):
        if r["clan"]:
            CLANS[r["family"]] = r["clan"], r["source"]
    for i, r in sheet(H1, 1):
        if re.fullmatch(r"CYP\d+", r["A"]) and r["B"].isdigit():
            CLANS.setdefault(r["A"], (r["B"], f"Hansen 2021 mmc2.xlsx sorted by CYP name B{i}"))
    for n in range(6, 12):
        for i, r in sheet(FIG, n):
            m = re.fullmatch(r"(CYP\d+[A-Z]+\d+) = old (CYP\d+[A-Z]+\d+)X?", r["A"].strip())
            if m:
                sp = r["B"].split("(")[0].strip().replace("_", " ")
                RENAMES[sp, m[2]].append(f"Figshare 26976037.v1 sheet{n}!A{i} {r['A']}")


def legacy() -> None:
    dates = dict(Ppa="2006-01-31", Smo="2011-05-11", Atr="2014-08-04", Osa="", Ath="",
                 Nnu="2012-10-31", Bdi="2014-08-04", Cpa="2008-05-16", Ptr="2004-12-30", Stu="2011-07-14")
    identifiers = dict(Ppa=r"\b\d{8,10}\b", Smo=r"\S+\|Selmo1\b", Atr=r"Ambotric[\d.]+",
                       Osa=r"^[A-Za-z]{1,4}\d{5,}(?:\.\d+)?[a-z]?", Ath=r"At[1-5]g\d{5}",
                       Bdi=r"Bradi\d+g\d+", Nnu=r"maker-\S+", Ptr=r"\S+\|Poptr1\b",
                       Cpa=r"GS_ORF_\d+_from_supercontig_\d+", Stu=r"iTAG gene:\S+")
    fa = helpers.read_fa(b.OUT / "plant_cyp_ref.fa")
    tab = {r["id"]: r for r in read(b.OUT / "plant_cyp_ref.tsv")}
    assert len(fa) == len(tab) == 2207 and set(fa) == set(tab)
    b.TXT = WORK
    for code, sp, _, path, reader, mode, foreign in b.SPECIES:
        sp = PATENS if code == "Ppa" else sp
        src = "Nelson_" + code
        best, stats, log, variants, _ = b.collect(code, path, reader, mode, foreign)
        text = b.text_of(b.RAW / path, reader) if reader == "html" else (WORK / (Path(path).name + ".txt")).read_text()
        blocks = re.split(r"(?m)^>", text)[1:]
        indices = {}
        for i, r in enumerate(b.records(text), 1):
            indices.setdefault((r["header"], "".join(r["seq"]).rstrip("*")), i)
        assert len(blocks) == stats["headers"]
        for _, reason, header, _ in log:
            event(src, sp, header, reason)
        for _, name, count, *_ in variants:
            for _ in range(count - 1):
                event(src, sp, name, "other_variant")
        for name, v in sorted(best.items()):
            uid = f"{code}_{name}"
            seq = b.AA.sub("X", v["raw"].replace("*", ""))
            assert fa[uid] == seq and tab[uid]["source_file"] == str(b.RAW / path)
            h = v["header"]
            i = indices[h, v["raw"]]
            token = b.parse_name(h, mode)[0] or h.split()[0]
            block = blocks[i-1]
            metadata = "\n".join(block.splitlines()[:5]) if code in {"Cpa", "Ptr", "Stu"} else h
            matches = set(re.findall(identifiers[code], metadata))
            accession = next(iter(matches)) if len(matches) == 1 else ""
            older = re.findall(r"\bold(?: name)?\s*(?:=\s*)?([A-Za-z0-9.]+)", h, re.I)
            older.extend(re.findall(r"\bCYP\d+[A-Z]+\.\d+\w*", h))
            flags = tab[uid]["flags"]
            if code == "Ppa":
                flags += ",trace_assembly"
            if code == "Stu" and not re.fullmatch(r"iTAG gene:chr\d+\.\d+", accession):
                accession = ""
            if re.search(r"\b(partial|incomplete|truncated|fragment)\b", h, re.I):
                flags += ",source_partial"
            if code == "Nnu":
                flags += ",mixed_source"
            add(src, uid, sp, {"Ppa": "moss", "Smo": "lycophyte"}.get(code, "angiosperm"),
                name, token, seq, b.RAW / path, f"header {i}", dates[code], "Nelson homepage file",
                accession, h, {"Ptr": "Poptr1", "Smo": "Selmo1"}.get(code, ""),
                "|".join(dict.fromkeys(older)), flags)
    assert len(DATA) == 2207

def hansen() -> None:
    for n, group in GROUPS.items():
        src = "Hansen_" + group
        a, s, d, q = {4: "ABCD", 5: "JEEK", 6: "HEEI", 7: "ABCE", 8: "ABCD", 9: "ABDE"}[n]
        for i, r in sheet(H2, n)[2:]:
            loc = f"{SHEETS[n]}!{a}{i}"
            raw = r[a].strip()
            label = r[s].strip()
            ident = r[d].strip()
            if n in (5, 6):
                match = re.fullmatch(r"([A-Z]{4}-\d+)-(?:[A-Z]{4}-)?([A-Za-z._]+)(?:-.*)?", label)
                label, ident = (match[2], match[1]) if match else ("", "")
            if n == 8:
                match = re.search(r"\b[A-Z]{4}-\d+", label)
                if match:
                    ident = match[0]
                    label = label[:match.start()].rstrip("- ")
            sp = label.split("(")[0].replace("_", " ").strip()
            # Figshare 26976037.v1 Gymnosperms B2416 explicitly disavows this species.
            if (not re.fullmatch("[A-Z][a-z]+ [a-z]+(?:-[a-z]+)*", sp) or sp.endswith(" sp")
                    or (n == 8 and "(moss)" in r[s]) or sp == "Oncotheca balansae"):
                event(src, sp or "unresolved", loc, "uncertain_taxon")
                continue
            m = re.fullmatch(f"({FULL})(?: = old (.+)|([ _]ortholog))?", raw)
            if not m:
                reason = ("pseudogene" if re.match(r"CYP\d+[A-Z]+\d+P", raw) else
                          "fragment" if re.search("fragment|partial|term", raw, re.I) else "irregular_name")
                event(src, sp, loc, reason)
                continue
            flags = "ortholog_label" if m[3] else ""
            if n == 5:
                flags += ",family_name_column"
            if "partial" in r["G"].lower() and n == 6:
                flags += ",source_partial"
            if sp == "Azolla fuliculoides":
                flags += ",source_spelling"
            if n == 9 and ("personal communication" in r["C"] or "conflict" in r["D"]):
                flags += ",source_caveat"
            stable = re.fullmatch(r"[A-Z]{4}-\d+|[A-Z]{1,4}\d+\.\d+|Gb_\d+|Yc_k40\.R\d+|"
                                  r"(?:Azfi|Sacu_v1\.1)_s\d+\.g\d+|(?:Phypa|Selmo)\d+_\d+-[A-Z]", ident)
            detail = " | ".join(dict.fromkeys(filter(None, [r[s], r["C"] if n == 9 else "", r[d],
                                                r["I"] if n == 5 else r["G"] if n == 6 else ""])))
            hint = {5: r["I"], 6: r["F"], 7: r["D"]}.get(n, "")
            clan = re.fullmatch(r"(?:plant seq )?(?:CYP)?(\d+)(?: clan)?", hint)
            add(src, f"H{n}_{i}", sp, group, m[1], r[a], r[q], H2, loc, "2021",
                "Hansen et al. incl. D.R. Nelson, Supplemental Data 2 named CYP list",
                ident if stable else "", detail, "v1.1" if ident.startswith("Sacu_v1.1_") else "",
                m[2] or "", flags, clan=clan[1] if clan else "",
                clan_src=f"Hansen 2021 mmc3.xlsx {SHEETS[n]} row {i}" if clan else "")


def fang() -> None:
    for i, r in sheet(FANG, 5, "Supporting Tables.xlsx")[2:]:
        if r["C"] not in {PATENS, "Picea glauca"}:
            continue
        loc = f"Table S5!B{i}"
        sp = r["C"]
        name = r["B"].removeprefix("Pg")
        if name.endswith(("p", "P")):
            event("Fang", sp, loc, "possible_pseudogene")
            continue
        assert re.fullmatch(FULL, name)
        add("Fang", f"Fang_{i}", sp, "moss" if sp == PATENS else "gymnosperm",
            name, r["B"], r["E"], FANG, loc, "2024", "Fang Table S5 compilation; assignment unverified",
            details=r["D"], flags="secondary_compilation")


def genbank() -> None:
    table = (RAW / "liao.html").read_text().split('id="T2"', 1)[1].split("</table>", 1)[0]
    taxus = {}
    for i, row in enumerate(re.findall("<tr[^>]*>(.*?)</tr>", table, re.S)[1:], 1):
        cells = [re.sub("<[^>]*>", "", c).strip() for c in re.findall("<td[^>]*>(.*?)</td>", row, re.S)]
        taxus[cells[0]] = i, cells
    assert len(taxus) == 118
    report = RAW / "41467_2022_32879_MOESM7_ESM.pdf"
    pdf = subprocess.check_output(["pdftotext", "-layout", str(report), "-"], text=True)
    ginkgo = {k: v for v, k in re.findall(r"(GbCYP\w+):\s*(ON\d+)", pdf)}
    luck = RAW / "PMC5594043.1.xml"
    text = " ".join(ET.parse(luck).getroot().itertext())
    conifer = {k: v for v, k in re.findall(r"(CYP79A\d+)\s*\(\s*(KX\d+)\s*\)", text)}
    assert len(ginkgo) == 15 and len(conifer) == 7
    for file in (RAW / "accessions.gb", RAW / "taxus.gb"):
        for record in file.read_text().strip().split("//")[:-1]:
            def field(pattern: str) -> str:
                v, = re.findall(pattern, record, re.M | re.S)
                return v.strip()
            version = field(r"^VERSION +(\S+)")
            acc = version.split(".")[0]
            sp = field(r"^  ORGANISM +([^\n]+)")
            protein = field(r'/protein_id="([^"]+)"')
            product = field(r'/product="([^"]+)"')
            seq = "".join(field(r'/translation="([^"]+)"').split())
            loc = f"{version} CDS {protein}"
            clan = clan_src = ""
            if acc in ginkgo:
                src, raw, other = "Forman", ginkgo[acc], report
                name = raw.removeprefix("Gb")
                assert sp == "Ginkgo biloba" and product == "cytochrome P450 " + name[3:]
                authority = "Forman 2022 reporting summary; D.R. Nelson performed CYPome analysis"
            elif acc in conifer:
                src, raw, other = "Luck", conifer[acc], luck
                name = raw
                assert product == name
                authority = "Luck 2017 cites D.R. Nelson, P450 Nomenclature Committee"
            else:
                assert sp == "Taxus chinensis" and acc.startswith("MF")
                src, name, other = "Liao", product, RAW / "liao.html"
                raw = "Tc" + name
                i, cells = taxus.pop(raw)
                raw = cells[0]
                loc += f"; Table 2 data row {i}"
                if len(seq) != int(cells[5]):
                    event(src, sp, loc, "table_length_mismatch")
                    continue
                clan, clan_src = cells[2], "Liao 2017 Table 2"
                authority = "Liao 2017 reports assignment by David Nelson"
            assert re.fullmatch(FULL, name)
            add(src, protein, sp, "gymnosperm", name, raw, seq, file, loc, field(r"^LOCUS[^\n]+ (\d+-\w+-\d+)"),
                authority, protein, product, flags="accession_subset", other=other, clan=clan, clan_src=clan_src)
    for i, cells in taxus.values():
        event("Liao", "Taxus chinensis", f"Table 2 data row {i} {cells[0]}", "outside_deposit")


def cyp716() -> None:
    file = RAW / "cyp716.fa"
    fasta = helpers.read_fa(file)
    seq = {k.split("|")[1] if "|" in k else k: v for k, v in fasta.items()}
    headers = {k: h[1:].strip() for k, h in zip(seq, (s for s in file.open() if s.startswith(">")), strict=True)}
    clades = {"pinophyta": "gymnosperm", "gnetales": "gymnosperm", "cycadophyta": "gymnosperm",
              "ginkgophyta": "gymnosperm", "Mosses": "moss", "liverworts": "liverwort",
              "lycopods": "lycophyte", "L Monilophytes": "fern", "E Monilophytes": "fern"}
    for i, r in sheet(C716, 1)[2:]:
        if r["G"] not in clades:
            continue
        loc = f"Sheet1!B{i}"
        sp = r["E"].strip()
        if r["C"] != "Genbank" or r["D"] not in seq:
            event("CYP716", sp, loc, "no_versioned_protein")
            continue
        name = re.fullmatch(r"[A-Za-z]+?(CYP716[A-Z]+\d+(?:v\d+)?)", r["B"])[1]
        header = headers[r["D"]]
        flags = "accession_subset,source_partial" if "partial" in header else "accession_subset"
        add("CYP716", f"Miet_{i}", sp, clades[r["G"]], name, r["B"], seq[r["D"]], C716, loc, "2017",
            "Miettinen Supplementary Dataset 1 Official name; P450 naming committee submission",
            r["D"], header, flags=flags, other=file)


def citrus() -> None:
    rows = sheet(S1, 1, "supplemental Tables S1-S6.xlsx")[3:]
    assert len(rows) == len({r["G"] for _, r in rows}) == 319
    assert len({r["A"] for _, r in rows}) == 301
    prot = helpers.read_fa(PEP)
    headers = Counter(l[1:].split()[0] for l in PEP.open() if l.startswith(">"))
    for i, r in rows:
        ident = r["G"]
        assert headers[ident] == 1 and r["F"] == ident + ".v1.0"
        seq = prot[ident].removesuffix("*")
        assert len(seq) == int(r["P"])
        flags = "external_only"
        if r["I"] == "-":
            flags += ",no_systematic_name"
        if re.match(r"CYP\d+[A-Z]+\d+P\b", r["I"]):
            flags += ",source_pseudogene"
        add("Citrus", ident, "Citrus clementina", "external", r["I"], r["I"], seq, S1, f"Table S1!G{i}",
            "2023", "uhac283 acknowledges D.R. Nelson for systematic naming", ident, r["F"], "v1.0",
            r["H"], flags, PEP, r["J"], r["K"].removeprefix("clan"), "uhac283 Table S1 K", r["A"])

def by(rows: list[dict], key: str) -> dict:
    groups = defaultdict(list)
    for row in rows:
        groups[row[key]].append(row)
    return groups


def duplicates(rows: list[dict], scope: str) -> dict:
    pairs = conflicts = groups = discordant = unknown = 0
    for group in by(rows, "sha256").values():
        n = c = 0
        for x, y in combinations(group, 2):
            external = (x["source"] == "Citrus") != (y["source"] == "Citrus")
            if scope == "external_vs_ref" and not external:
                continue
            if scope == "within_species" and x["species"] != y["species"]:
                continue
            if scope == "across_species" and x["species"] == y["species"]:
                continue
            n += 1
            if "-" in (x["name"], y["name"]):
                unknown += 1
            else:
                c += x["name"] != y["name"]
        pairs += n
        conflicts += c
        groups += bool(n)
        discordant += bool(c)
    return dict(scope=scope, hashes=groups, pairs=pairs, different_name_hashes=discordant,
                different_name_pairs=conflicts, pairs_missing_name=unknown)


def freeze(rows: list[dict], folder: Path) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    fa = folder / "sequences.fa"
    seq = {r["id"]: r.pop("seq") for r in rows}
    assert len(seq) == len(rows)
    helpers.write_fa(seq, fa)
    assert helpers.read_fa(fa) == seq
    table = WORK / (folder.name + ".tbl")
    subprocess.run(["hmmsearch", "--cut_ga", "--noali", "--tblout", str(table),
                    "-o", "/dev/null", str(b.RAW / "PF00067.hmm"), str(fa)], check=True)
    passed = {line.split()[0] for line in table.read_text().splitlines() if not line.startswith("#") and line.strip()}
    assert passed <= seq.keys() and "# [ok]" in table.read_text()
    table.unlink()
    for r in rows:
        r["pfam_ga"] = "pass" if r["id"] in passed else "fail"
        r["tier"] = "candidate" if r["flags"] or r["pfam_ga"] == "fail" else "verified"
    write(folder / "records.tsv", rows)


def summarize(ref: list[dict], cit: list[dict]) -> None:
    for k in ("source", "species"):
        fields = sorted({e["result"] for e in FLOW} - {"kept"})
        output = []
        for name, events in sorted(by(FLOW, k).items()):
            c = Counter(e["result"] for e in events)
            output.append({k: name, "seen": len(events), "kept": c["kept"], "dropped": len(events)-c["kept"],
                           **{f: c[f] for f in fields}})
        assert sum(r["kept"] for r in output) == len(DATA)
        write(QC / (k + "_flow.tsv"), output)
    write(QC / "drops.tsv", [e for e in FLOW if e["result"] != "kept"])
    counts = []
    for dataset, rows in [("reference", ref), ("external", cit)]:
        for key in ("taxon_group", "source"):
            for label, subset in sorted(by(rows, key).items()):
                for tier, sub in sorted(by(subset, "tier").items()):
                    counts.append(dict(dataset=dataset, axis=key, label=label, tier=tier,
                                       species=len(by(sub, "species")), records=len(sub),
                                       pfam_pass=sum(r["pfam_ga"] == "pass" for r in sub)))
    write(QC / "counts.tsv", counts)
    for tier in ("verified", "candidate", "all"):
        sub = [r for r in ref if tier == "all" or r["tier"] == tier]
        species = sorted(by(sub, "species"))
        matrix = []
        for fam, entries in sorted(by(sub, "family").items(), key=lambda p: int(p[0][3:])):
            c = Counter(r["species"] for r in entries)
            matrix.append({"family": fam, **{s: c[s] for s in species}})
        write(QC / f"family_species_{tier}.tsv", matrix)
    write(QC / "length_outliers.tsv", [dict(id=r["id"], length=r["length"]) for r in ref
                                      if not 430 <= r["length"] <= 600])
    write(QC / "duplicates.tsv", [duplicates(ref, "within_species"), duplicates(ref, "across_species"),
                                  duplicates(cit, "external_only"), duplicates(DATA, "external_vs_ref")])


def main() -> None:
    if not __debug__ or sys.platform != "darwin":
        raise RuntimeError("Run on macOS with assertions enabled")
    b.check_manifest()
    for path, row in MANIFEST.items():
        if path.parent in (RAW.resolve(), CIT.resolve()):
            assert b.sha256(path) == row["sha256"], path
    for out in (WORK, QC):
        out.mkdir(parents=True, exist_ok=True)
    evidence()
    legacy()
    hansen()
    fang()
    genbank()
    cyp716()
    ref = DATA.copy()
    for group in by(ref, "sha256").values():
        if len({r["name"] for r in group}) > 1:
            for r in group:
                r["flags"] = (r["flags"] + ",identical_sequence_different_name").strip(",")
    ids = Counter((r["species"], r["accession"]) for r in ref)
    samples = defaultdict(set)
    for r in ref:
        if re.fullmatch(r"[A-Z]{4}-\d+", r["accession"]):
            samples[r["accession"][:4]].add(r["species"])
    for r in ref:
        if len(samples.get(r["accession"][:4], ())) > 1:
            r["flags"] = (r["flags"] + ",ambiguous_1kp_taxon").strip(",")
        if r["accession"] and ids[r["species"], r["accession"]] > 1:
            r["flags"] = (r["flags"] + ",repeated_accession").strip(",")
    citrus()
    cit = DATA[len(ref):]
    assert len(cit) == 319 and not any("Citrus" in r["species"] or "Ciclev" in r["id"] for r in ref)
    freeze(ref, REF)
    freeze(cit, CIT)
    summarize(ref, cit)
    print(len(ref), "reference records;", len(cit), "external records")


if __name__ == "__main__":
    main()
