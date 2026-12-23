"""Screen of the genome surveys and their admission from archived evidence."""
import gzip
import json
import os
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
from urllib.parse import parse_qs, urlparse
from zipfile import ZipFile

sys.path[:0] = [str(Path(__file__).resolve().parents[2]/d) for d in ('not_runnable/data_building', 'rebuild_sequences', 'methods')]
import build_ref_v2 as v

RAW = v.b.RAW / "exp06"
SRC = RAW / "sources"
PMC = RAW / "pmc"
OUT = Path("data/checks/surveys")
CAND = v.CIT.parent / "candidates.tsv"


def search_log() -> None:
    paths = {p.resolve() for p in RAW.rglob("*") if p.is_file() and p.name != ".DS_Store"}
    assert paths == {p for p in v.MANIFEST if RAW.resolve() in p.parents}
    for path in paths | {v.H2.resolve(), v.FIG.resolve()}:
        assert v.b.sha256(path) == v.MANIFEST[path]["sha256"], path
    rows = []
    for i in range(24):
        file = RAW / f"search/q{i}.json"
        meta = v.MANIFEST[file.resolve()]
        data = json.loads(file.read_text())
        query = parse_qs(urlparse(meta["source_url"]).query)["query"][0]
        rows.append(dict(search=file.stem, date=meta["download_date"], query=query,
                         hits=data["hitCount"], returned=len(data["resultList"]["result"]),
                         file=file, url=meta["source_url"]))
    v.write(OUT / "search.tsv", rows)


def headers(file: Path, wanted: set[str]) -> dict[str, tuple[int, str]]:
    """Use complete tokens only. Store just length and gene tag for matched IDs."""
    found = {}
    key = ""
    with (gzip.open if file.suffix == ".gz" else open)(file, "rt") as stream:
        for line in stream:
            if line.startswith(">"):
                key = line[1:].split()[0]
                if key in wanted:
                    assert key not in found
                    gene = re.search(r"\sgene:(\S+)", line)
                    found[key] = (0, gene[1] if gene else "")
            elif key in wanted:
                length, gene_id = found[key]
                found[key] = (length + len(line.strip()), gene_id)
    return found


def id_checks() -> dict[str, dict]:
    rows = []

    def compare(species: str, table: Path, column: str, ids: list[str],
                protein: Path, same: bool = False) -> dict:
        assert ids and all(ids)
        matches = headers(protein, set(ids))
        rows.append(dict(species=species, table=table, column=column, protein=protein,
                         version="paper" if same else "alternative_only", rows=len(ids),
                         ids=len(set(ids)), exact=len(matches), gene_tag_matches="",
                         length_matches="", full_named_genes_ge400="", length_mismatch=""))
        return matches

    folder = PMC / "7052972"
    for n, species, code, pep, length in [
        (1, "Triticum aestivum", "Triticum_aestivum.TGACv1", "C", "D"),
        (2, "Zea mays", "Zea_mays.AGPv4", "D", "E"),
    ]:
        table = folder / f"12870_2020_2288_MOESM{n}_ESM.xlsx"
        data = v.sheet(table, 1)[8:]
        matches = compare(species, table, f"S{n} {pep}", [r[pep] for _, r in data],
                          folder / f"{code}.pep.all.fa.gz", True)
        genes = set()
        errors = []
        tags = 0
        for i, r in data:
            aa, gene = matches[r[pep]]
            tags += gene == r["B"]
            if aa != int(r[length]):
                errors.append(f"{length}{i} {r[pep]} {r[length]} vs {aa}")
            if aa >= 400 and re.fullmatch(r"(?:Ta|Zm)CYP\d+[A-Z]+\d+[a-z]?(?:v\d+)?(?:_\w+)?", r["A"]):
                genes.add(r["B"])
        rows[-1].update(gene_tag_matches=tags, length_matches=len(data) - len(errors),
                        full_named_genes_ge400=len(genes), length_mismatch=" | ".join(errors))
    horse = PMC / "10576086/41467_2023_42253_MOESM5_ESM.xlsx"
    compare("Aesculus chinensis", horse, "Data 2 A", [r["A"] for _, r in v.sheet(horse, 1)[2:]],
            SRC / "Aesch.pep")
    weeds = PMC / "12008746/evaf065_supplementary_data.zip"
    s6 = v.sheet(weeds, 6, "Conyza_supplementary_material_GBE_R1.xlsx")[3:]
    compare("Conyza bonariensis", weeds, "S6 D", [r["D"] for _, r in s6 if r["D"]],
            SRC / "EbonIWGC.pep")
    ids = [r["B"] for _, r in s6 if r["B"]]
    rows.append(dict(species="Conyza sumatrensis", table=weeds, column="S6 B", protein="",
                     version="unavailable", rows=len(ids), ids=len(set(ids)), exact=""))
    goat = SRC / "Table S1.xlsx"
    compare("Aegilops tauschii", goat, "S1 tab8 I",
            [r["I"] for _, r in v.sheet(goat, 8) if r["I"].startswith("chr")], SRC / "aet.faa.gz")
    mt = PMC / "8467197/ijms-22-09957-s001.zip"
    with tempfile.TemporaryDirectory(dir="work") as tmp, ZipFile(mt) as z:
        pdf = Path(tmp) / "mt.pdf"
        pdf.write_bytes(z.read("Supporting information 20210820.pdf"))
        md = pdf.with_suffix(".md")
        subprocess.run(["lit", "parse", str(pdf), "--format", "markdown", "--no-ocr", "-o", str(md)],
                       env={**os.environ, "DO_NOT_TRACK": "1"}, check=True, stdout=subprocess.DEVNULL)
        ids = re.findall(r"Medtr[\w.]+", md.read_text().split("# Table S2")[0])
    compare("Medicago truncatula", mt, "PDF S1 Gene ID", ids, SRC / "Mt4.0.pep.fa.gz")
    with gzip.open(SRC / "Mt4.0.pep.fa.gz", "rt") as stream:
        tags = {tag[1] for line in stream if line.startswith(">")
                if (tag := re.search(r"\sgene:(\S+)", line))}
    rows[-1]["gene_tag_matches"] = len(tags.intersection(ids))
    v.write(OUT / "id_checks.tsv", rows)
    return {r["species"]: r for r in rows}


# Each text fragment must occur in the cited archived article.
CLAIMS = {
    "4262458": ("Classification and characterization of full-length S. miltiorrhiza CYP450 genes",
                "Then, the name of the CYP450 proteins was assigned by Prof. David Nelson."),
    "7372880": ("Identification and classification of CYPs",
                "All full-length CYPs were classified and named by Prof. Dr. David R. Nelson."),
    "6394206": ("Acknowledgements",
                "We thank Dr. David Nelson (University of Tennessee, Health Science Center) for annotating the new P450s."),
    "9284817": ("Methods, Analysis of the CYP genes",
                "All RmCYP protein sequences were submitted to P450 nomenclature committee (DavidNelson: [email removed]) to obtain uniform nomenclature."),
    "12356260": ("Acknowledgments",
                 "We thank D. Nelson (The University of Tennessee Health Science Center) of the P450 Nomenclature Committee for the naming of the P450s."),
    "10849598": ("Acknowledgments",
                 "We also thank D. Nelson of P450 nomenclature committee for naming the CYPs."),
    "12018834": ("SpRAS And SpCYP98As participate in the biosynthesis of rosmarinic acid",
                 "These genes were successfully cloned using specific primers and were designated as SpCYP98A75, SpCYP98A76, SpCYP98A77 and SpCYP98A78 by the Cytochrome P450 Nomenclature Committee."),
    "5913652": ("Estimation of P450 genes",
                "The CYP80 and CYP82 genes were estimated from the draft genome and were named by the P450 nomenclature committee (Dr. D.R. Nelson, University of Tennessee) (Supplementary Table S5)."),
    "3095325": ("Soybean cytochrome P450 genes",
                "Additionally, we were able to identify 13 new pseudogenes from the domain searches, which were later confirmed and classified by the P450 nomenclature committee and updated in the cytochrome P450 database (as of September, 2010)."),
    "10576086": ("Author contributions",
                 "D.R.N named all the Aesculus genome P450 sequences."),
    "12008746": ("Results, Identification, Nomenclature, and Classification of Cytochrome P450 Monooxygenase Genes",
                 "A total of 810 and 865 CYP candidate genes were identified from C. bonariensis and C. sumatrensis, respectively, which were named by the CYP International Nomenclature Commission."),
    "8467197": ("Acknowledgments",
                "The authors would like to thank David Nelson from University of Tennessee for the nomenclature of MtP450 genes and Jinyue Liu for the initial collection of MtP450 gene information."),
    "9937507": ("Acknowledgments (Marchantia only)",
                "The authors would like to thank Professor David Nelson for the nomenclature of Marchantia polymorpha CYPs in this article, and Dr Sandy Hetherington for his input and advice on the methods."),
    "7052972": ("Methods, Identification and characterization of TaCYP450s and ZmCYP450s",
                "Then all maize and wheat candidates were submitted to the Standardized Cytochrome P450 Nomenclature Committee (David Nelson: [email removed]) for uniform nomenclature."),
    "8664484": ("CYP genes",
                "A total of 552 cytochrome P450 (CYP) genes were manually annotated in Aet v5.0 and compared with those annotated in wheat (Supplementary Table S1 at Nelson tabs)."),
}


def candidates(ref: Counter, checks: dict) -> list[dict]:
    rows = v.read(Path("not_runnable/data_building/survey_sources.tsv"))
    for tab, groups in {
        6: {"liverwort": ["Marchantia paleacea"]},
        8: {"moss": ["Pohlia nutans", "Hypnum curvifolium", "Entodon seductrix"]},
        9: {"lycophyte": ["Huperzia serrata", "Isoetes taiwanensis", "Selaginella lepidophylla"]},
        10: {"fern": ["Alsophila spinulosa", "Pteridium aquilinum"]},
        11: {"gymnosperm": ["Gnetum montanum", "Callitropsis nootkatensis", "Taxus cuspidata"]},
        12: {"Laurales": ["Cinnamomum kanehirae"], "Chloranthales": ["Sarcandra glabra"]},
        13: {"Poales": ["Saccharum spontaneum", "Echinochloa crus-galli", "Echinochloa colona",
                        "Echinochloa oryzicola", "Poa annua", "Phalaris minor"]},
        14: {"Caryophyllales": ["Chenopodium album", "Chenopodium formosanum"],
             "Malvales": ["Gossypium barbadense"], "Myrtales": ["Eucalyptus grandis"],
             "Asterales": ["Chrysanthemum nankingense"], "Lamiales": ["Olea europaea"]},
    }.items():
        counts = Counter(r["B"].replace("_", " ").split(" (")[0] for _, r in v.sheet(v.FIG, tab))
        for group, names in groups.items():
            for name in names:
                assert counts[name], name
                rows.append(dict(species=name, order_or_group=group, source=f"Figshare sheet{tab}",
                                 gate="reference" if ref[name] else "lead",
                                 evidence=f"{counts[name]} label rows (not genes). No release-specific ID crosswalk in name list."))
    for r in rows:
        src, name = r["source"], r["species"]
        url = ""
        path = None
        if src.isdigit():
            path = PMC / src / f"PMC{src}.1.xml"
            url = f"https://pmc.ncbi.nlm.nih.gov/articles/PMC{src}/"
            if src in CLAIMS:
                where, quote = CLAIMS[src]
                assert quote in " ".join("".join(ET.parse(path).getroot().itertext()).split())
                r.update(location=where, quote=quote)
        elif src.startswith("q"):
            q, index = src.split(":")
            path = RAW / "search" / f"{q}.json"
            hit = json.loads(path.read_text())["resultList"]["result"][int(index)]
            r["evidence"] += " " + hit["title"]
            if hit.get("doi"):
                url = "https://doi.org/" + hit["doi"]
        elif src.startswith("Figshare"):
            path = v.FIG
        elif src.startswith("Hansen"):
            path = v.H2
        elif src.startswith("Warren"):
            url = "https://doi.org/10.1111/tpj.12886"
        else:
            path = RAW / src
            assert path.is_file()
        if path and path.is_file():
            path = path.resolve().relative_to(Path.cwd())
            url = url or v.MANIFEST[path.resolve()]["source_url"]
        else:
            path = ""
        assert (r["gate"] == "reference") == bool(ref[name]), name
        check = checks.get(name, {}) if src.isdigit() else {}
        r.update(status="not_admitted", ref_records=ref[name], file=path, url=url,
                 table_ids=check.get("ids", ""), version=check.get("version", ""),
                 exact=check.get("exact", ""), full_named_genes_ge400=check.get("full_named_genes_ge400", ""))
    return rows


def proposals(records: list[dict]) -> None:
    old = "Azolla fuliculoides"
    affected = [r for r in records if r["species"] == old]
    assert len(affected) == 124 and all("Azfi_s" in r["source_details"] for r in affected)
    fern = dict(v.sheet(v.H2, 8))[6]
    assert fern["B"].startswith("Azolla_fuliculoides ") and fern["C"] == "Azfi_s0091.g042876"
    ncbi = RAW / "azolla.xml"
    tax = ET.parse(ncbi).find("Taxon")
    assert tax.findtext("Rank") == "species"
    v.write(v.REF / "species_label_fixes.tsv", [
        dict(original=old, proposed=tax.findtext("ScientificName"), taxid=tax.findtext("TaxId"),
             status="proposal_only", affected=len(affected), file=ncbi, url=v.MANIFEST[ncbi.resolve()]["source_url"],
             evidence="Hansen Supplemental Data 2 Overview A17 FernBase, Fern B6/C6 Azolla_fuliculoides / Azfi_s0091.g042876. All 124 use Azfi_s. Figshare 26976037.v1 sheet 10 B28 Azolla.filiculoides. NCBI species record confirms target spelling, not a synonym claim.")])
    entries = []
    for paper, doi, loc, quote, pairs in [
        ("Nelson 2004", "10.1104/pp.104.039826", "Fig. 5 caption",
         "Notice that CYP83, CYP99, and CYP726 are inside the CYP71 family.",
         [(83, 71), (99, 71), (726, 71)]),
        ("Nelson 2004", "10.1104/pp.104.039826", "Discussion, paragraph starting Another of the missing rice families",
         "Historically, CYP712 was given a separate family name, but it should be treated as a subfamily of CYP705 (Fig. 5).",
         [(712, 705)]),
        ("Bak 2011", "10.1199/tab.0144", "CYP83, paragraph 1",
         "Despite the fact that they phylogenetically belong to the CYP71 family, they have retained their initial naming to avoid conflicts in the literature.",
         [(83, 71)]),
        ("Hansen 2021", "10.1016/j.molp.2021.06.028", "Box 1, p. 1245",
         "Accordingly, on a few occasions, family merger has occurred where CYP83, CYP99, and CYP726 have been absorbed into the large CYP71 family, CYP723 has merged into the CYP89 family, and CYP705 is now viewed as a Brassicales-specific subfamily of CYP712.",
         [(83, 71), (99, 71), (726, 71), (723, 89), (705, 712)]),
    ]:
        for child, parent in pairs:
            entries.append(dict(child=f"CYP{child}", parent=f"CYP{parent}", source=paper, doi=doi,
                                location=loc, quote=quote, status="proposal_only",
                                direction_conflict=int(child in (705, 712))))
    v.write(v.REF / "nested_map.tsv", entries)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    Path("work").mkdir(exist_ok=True)
    search_log()
    records = v.read(v.REF / "records.tsv")
    from admit_surveys import rebuild
    checks = id_checks()
    original = candidates(Counter(r["species"] for r in records), checks)
    rebuild(original, checks, records)
