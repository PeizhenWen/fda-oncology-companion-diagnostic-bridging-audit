#!/usr/bin/env python3
"""
Stage 1B: Complementary Sanctioned Open Data Acquisition — FDA Oncology Companion Diagnostics Lifecycle Audit
  1. Corrected openFDA Non-Oncology IVD Recall Root-Cause Calibration Baseline
     (openfda.medical_specialty_description: Clinical Chemistry, Microbiology, Hematology, Immunology, Pathology)
     + Exact openFDA DEN170058 (MSK-IMPACT De Novo) metadata record.
  2. Official NCBI PMC Open-Access Full-Text JATS XML Corpus of Landmark Peer-Reviewed
     FDA CDx Analytical & Clinical Validation / Bridging Concordance Studies (covering
     all 5 platforms: Liquid ctDNA NGS, Tissue NGS + MSK-IMPACT, PCR, IHC, FISH/ISH)
     + PLOS ONE CC-BY open-access PDF verification via pdfplumber for FoundationOne CDx &
     FoundationOne Liquid CDx.
  3. ClinicalTrials.gov API v2 CDx bridging & validation trials.
  4. Full SHA-256 cryptographic lock across _WORK/01_raw_data/ -> SHA256SUMS.txt &
     _WORK/06_verification/raw_data_sha256.json.
"""
import gzip
import hashlib
import json
import re
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import pdfplumber
import requests

BASE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = BASE_DIR / "_WORK" / "01_raw_data"
PRIM_DIR = RAW_DIR / "primary"
VAL_DIR = RAW_DIR / "validation"
VER_DIR = BASE_DIR / "_WORK" / "06_verification"
for d in (PRIM_DIR, VAL_DIR, VER_DIR):
    d.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AcademicCDxRegulatoryAudit/1.0"})


def save_json(path: Path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False), encoding="utf-8")


def save_gz(path: Path, obj):
    with gzip.open(path, "wt", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False)


def fda_get(endpoint: str, params: dict, retries: int = 5):
    url = f"https://api.fda.gov/{endpoint}.json"
    for att in range(retries):
        try:
            r = SESSION.get(url, params=params, timeout=35)
            time.sleep(0.28)
            if r.status_code == 404:
                return None
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(2.0 * (att + 1))
                continue
            r.raise_for_status()
            return r.json()
        except Exception as e:
            if att == retries - 1:
                print(f"  [FDA ERR] {endpoint}: {e}", flush=True)
                return None
            time.sleep(2.0 * (att + 1))
    return None


def fetch_ivd_baseline_and_denovo():
    print("[1/4] Fetching corrected openFDA IVD recall baseline & DEN170058 De Novo...", flush=True)
    specs = ["Clinical Chemistry", "Microbiology", "Hematology", "Immunology", "Pathology"]
    by_spec = {}
    for sp in specs:
        q = f'openfda.medical_specialty_description:"{sp}"'
        d_tot = fda_get("device/recall", {"search": q, "limit": 1})
        d_rc = fda_get("device/recall", {"search": q, "count": "root_cause_description.exact", "limit": 100})
        d_ev = fda_get("device/event", {"search": f'device.openfda.medical_specialty_description:"{sp}"', "limit": 1})
        by_spec[sp] = {
            "total_recalls": int(d_tot["meta"]["results"]["total"]) if d_tot else 0,
            "total_maude": int(d_ev["meta"]["results"]["total"]) if d_ev else 0,
            "root_causes": d_rc.get("results", []) if d_rc else [],
        }

    q_pool = 'openfda.medical_specialty_description:("Clinical Chemistry" OR "Microbiology" OR "Hematology" OR "Immunology" OR "Pathology")'
    d_all_rec = fda_get("device/recall", {"search": q_pool, "limit": 1})
    d_all_rc = fda_get("device/recall", {"search": q_pool, "count": "root_cause_description.exact", "limit": 100})
    d_all_ev = fda_get("device/event", {"search": 'device.openfda.medical_specialty_description:("Clinical Chemistry" OR "Microbiology" OR "Hematology" OR "Immunology" OR "Pathology")', "limit": 1})
    # Also overall non-IVD medical device recall root cause baseline for reference
    d_nonivd_rec = fda_get("device/recall", {"limit": 1})
    d_nonivd_rc = fda_get("device/recall", {"count": "root_cause_description.exact", "limit": 100})
    d_all_maude = fda_get("device/event", {"limit": 1})

    # Exact DEN170058 De Novo record
    d_den_510k = fda_get("device/510k", {"search": 'k_number:"DEN170058"', "limit": 5})
    d_den_cls = fda_get("device/classification", {"search": 'product_code:"PZM"', "limit": 5})

    save_json(PRIM_DIR / "openfda_ivd_baseline_calibration.json", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "ivd_specialties": specs,
        "pooled_ivd_recall_total": int(d_all_rec["meta"]["results"]["total"]) if d_all_rec else 0,
        "pooled_ivd_maude_total": int(d_all_ev["meta"]["results"]["total"]) if d_all_ev else 0,
        "pooled_ivd_root_causes": d_all_rc.get("results", []) if d_all_rc else [],
        "all_fda_recall_total": int(d_nonivd_rec["meta"]["results"]["total"]) if d_nonivd_rec else 0,
        "all_fda_maude_total": int(d_all_maude["meta"]["results"]["total"]) if d_all_maude else 0,
        "all_fda_root_causes": d_nonivd_rc.get("results", []) if d_nonivd_rc else [],
        "by_specialty": by_spec,
        "den170058_denovo_record": d_den_510k.get("results", []) if d_den_510k else [],
        "pzm_classification_record": d_den_cls.get("results", []) if d_den_cls else [],
    })
    print(
        f"  IVD Baseline: pooled recalls={int(d_all_rec['meta']['results']['total']) if d_all_rec else 0:,}, "
        f"pooled MAUDE={int(d_all_ev['meta']['results']['total']) if d_all_ev else 0:,}",
        flush=True,
    )


# Curated landmark open-access PMC validation articles across all 5 FDA CDx platforms
PMC_CORPUS = [
    # Liquid Biopsy ctDNA NGS CDx (P190032, P200010, etc.)
    ("7518588", "Liquid_NGS", "FoundationOne Liquid CDx (P190032) analytical & clinical validation"),
    ("10325630", "Liquid_NGS", "Guardant360 CDx (P200010) clinical validation KRAS G12C sotorasib"),
    ("8974570", "Liquid_NGS", "Guardant360 plasma MSI clinical validity vs tissue"),
    ("12417970", "Liquid_NGS", "FoundationOne Liquid CDx BRAF V600E colorectal cancer clinical validity"),
    ("13416939", "Liquid_vs_Tissue_NGS", "Tissue and Liquid CDx clinical validation BRAF V600E NSCLC"),
    ("13182812", "Liquid_vs_Tissue_NGS", "Tissue vs ctDNA HRR/BRCA gene mutation concordance"),
    ("12217283", "Liquid_vs_Tissue_NGS", "Breast cancer tissue vs blood NGS concordance"),
    ("12770931", "Liquid_vs_Tissue_NGS", "Liquid vs tissue biopsy concordance for actionable mutations"),
    ("12163596", "Liquid_NGS", "Round-robin RET rearrangement detection in ctDNA"),
    ("9271474", "Liquid_NGS", "Comprehensive ctDNA genotyping vs standard tissue"),
    ("12316276", "Liquid_NGS", "Liquid biopsy analytical validation & coverage study"),
    # Tissue NGS CDx & Class II PZM (P170019, P160045, DEN170058, etc.)
    ("8926248", "Tissue_NGS", "FoundationOne CDx (P170019) analytical & clinical validation"),
    ("13212050", "Tissue_NGS", "FoundationOne CDx pan-tumor RET fusion CDx bridging"),
    ("11401835", "Tissue_NGS", "FoundationOne CDx pan-tumor MSI-H pembrolizumab validation"),
    ("12622852", "Tissue_NGS", "FoundationOne pan-tumor HRDsig tissue analytical validation"),
    ("7812068", "Tissue_NGS", "Oncomine Dx Target Test (P160045) QNS & tissue success rate"),
    ("12559205", "Tissue_NGS", "Comprehensive genomic profiling vs Oncomine Dx Target Test"),
    ("11139982", "Tissue_NGS", "Oncomine Dx Target Test diagnostic performance concordance"),
    ("13771764", "Tissue_NGS", "Ion Torrent Oncomine Dx Express Test analytical & clinical validation"),
    ("5437632", "ClassII_PZM", "MSK-IMPACT (DEN170058) clinical validation"),
    ("8304506", "ClassII_PZM", "MSK-IMPACT FDA De Novo regulatory evaluation"),
    # PCR CDx (OWD, PJG)
    ("4879158", "PCR_Tissue", "cobas KRAS Mutation Test clinical validation"),
    ("3394984", "PCR_Tissue", "therascreen vs cobas KRAS FFPE concordance"),
    ("11003689", "PCR_Plasma_Tissue", "cobas EGFR Mutation Test v2 performance"),
    ("11736281", "PCR_Plasma_Tissue", "Tissue vs plasma EGFR mutation concordance in NSCLC"),
    ("6502955", "PCR_Plasma_Tissue", "cobas EGFR Mutation Test v2 plasma concordance"),
    ("7339159", "PCR_Tissue", "therascreen FGFR RNA assay validation"),
    ("10705222", "HRD_NGS_PCR", "Three HRD assays (incl myChoice CDx) concordance"),
    # IHC & FISH/ISH CDx (PLS, MVC, NYQ, PKW, OWE, QNH)
    ("12487655", "IHC_PDL1", "Clinical interchangeability of FDA PD-L1 IHC assays in NSCLC"),
    ("6720992", "IHC_PDL1", "Concordance among four FDA-approved PD-L1 IHC assays"),
    ("7311361", "IHC_PDL1", "PD-L1 SP142 vs 22C3/SP263 concordance in TNBC"),
    ("10237432", "IHC_PDL1", "PD-L1 IHC 22C3 pharmDx CPS concordance"),
    ("8343532", "IHC_ISH_HER2", "HercepTest / HER2 CDx clinical concordance"),
    ("9218556", "IHC_ALK_vs_ctDNA", "Tissue ALK IHC vs plasma ALK NGS concordance"),
    # Regulatory SSED audit
    ("12181087", "Regulatory_SSED", "Companion Diagnostic FDA Review Flexibilities NSCLC SSED audit"),
]


def parse_pmc_xml_tables(xml_txt: str):
    root = ET.fromstring(xml_txt)
    title_el = root.find(".//article-meta/title-group/article-title")
    title = re.sub(r"\s+", " ", "".join(title_el.itertext())).strip() if title_el is not None else ""
    journal = (root.findtext(".//journal-meta/journal-title-group/journal-title") or "").strip()
    pmid, doi, pmcid = "", "", ""
    for aid in root.findall(".//article-meta/article-id"):
        t = aid.attrib.get("pub-id-type", "")
        if t == "pmid":
            pmid = (aid.text or "").strip()
        elif t == "doi":
            doi = (aid.text or "").strip()
        elif t in ("pmc", "pmcid"):
            pmcid = (aid.text or "").strip()
    year = (root.findtext(".//article-meta/pub-date/year") or "").strip()
    abstract = re.sub(r"\s+", " ", " ".join("".join(a.itertext()) for a in root.findall(".//article-meta/abstract"))).strip()
    body_txt = re.sub(r"\s+", " ", " ".join("".join(b.itertext()) for b in root.findall(".//body"))).strip()

    tables = []
    for tw in root.findall(".//table-wrap"):
        lbl = re.sub(r"\s+", " ", "".join((tw.find("label") or ET.Element("x")).itertext())).strip()
        cap = re.sub(r"\s+", " ", "".join((tw.find("caption") or ET.Element("x")).itertext())).strip()
        rows = []
        for tr in tw.findall(".//tr"):
            cells = [re.sub(r"\s+", " ", "".join(c.itertext())).strip() for c in tr.findall("./*")]
            if cells:
                rows.append(cells)
        foot = re.sub(r"\s+", " ", " ".join("".join(fn.itertext()) for fn in tw.findall(".//table-wrap-foot"))).strip()
        tables.append({"label": lbl, "caption": cap, "rows": rows, "footnote": foot[:600]})

    # Extract explicit PPA / NPA / QNS / failure-rate snippets from full text
    ppa_snips = re.findall(r"[^.]{0,120}(?:positive percent agreement|\bPPA\b)[^.]{0,180}\.", body_txt, flags=re.I)[:20]
    qns_snips = re.findall(r"[^.]{0,120}(?:quantity not sufficient|\bQNS\b|failed QC|invalid rate|insufficient tissue|assay failure|evaluable samples)[^.]{0,180}\.", body_txt, flags=re.I)[:15]
    nct_ids = sorted(set(re.findall(r"\bNCT\d{8}\b", body_txt + " " + abstract)))

    return {
        "pmcid": f"PMC{pmcid}" if pmcid and not pmcid.startswith("PMC") else pmcid,
        "pmid": pmid,
        "doi": doi,
        "year": year,
        "journal": journal,
        "title": title,
        "nct_ids": nct_ids,
        "n_tables": len(tables),
        "tables": tables,
        "ppa_snippets": ppa_snips,
        "qns_snippets": qns_snips,
        "abstract_excerpt": abstract[:1200],
    }


def fetch_pmc_validation_corpus():
    print(f"[2/4] Fetching {len(PMC_CORPUS)} open-access PMC FDA CDx validation full-text XMLs...", flush=True)
    parsed = []
    raw_xmls = {}
    for num_id, platform, note in PMC_CORPUS:
        for att in range(3):
            try:
                r = SESSION.get(
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                    params={"db": "pmc", "id": num_id, "retmode": "xml"},
                    timeout=35,
                )
                time.sleep(0.38)
                if r.status_code == 200 and "<article" in r.text:
                    info = parse_pmc_xml_tables(r.text)
                    info["requested_pmc"] = f"PMC{num_id}"
                    info["platform_group"] = platform
                    info["curated_note"] = note
                    parsed.append(info)
                    raw_xmls[f"PMC{num_id}"] = r.text
                    print(f"  OK PMC{num_id} [{platform}]: {info['n_tables']} tables, {len(info['ppa_snippets'])} PPA snips, {len(info['nct_ids'])} NCTs", flush=True)
                    break
            except Exception as e:
                if att == 2:
                    print(f"  ERR PMC{num_id}: {e}", flush=True)
                time.sleep(1.5)

    save_gz(VAL_DIR / "pmc_oa_cdx_validation_xml_corpus.json.gz", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "article_count": len(parsed),
        "articles": parsed,
    })

    # Also verify CC-BY PLOS ONE PDFs directly with pdfplumber (FoundationOne Liquid CDx & FoundationOne CDx)
    print("[2b/4] Downloading CC-BY PLOS ONE validation PDFs for pdfplumber dual-format audit...", flush=True)
    plos_pdfs = [
        ("FoundationOne_Liquid_CDx_Woodhouse2020_PLOSONE.pdf", "https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0237802&type=printable"),
        ("FoundationOne_CDx_Milbury2022_PLOSONE.pdf", "https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0264138&type=printable"),
    ]
    pdf_audit = []
    for fname, url in plos_pdfs:
        try:
            r = SESSION.get(url, timeout=45, allow_redirects=True)
            time.sleep(0.5)
            if r.status_code == 200 and r.content[:4] == b"%PDF":
                out_p = VAL_DIR / fname
                out_p.write_bytes(r.content)
                with pdfplumber.open(str(out_p)) as pdf:
                    n_pages = len(pdf.pages)
                    txt_all = "\n".join((pg.extract_text() or "") for pg in pdf.pages)
                    n_ppa = len(re.findall(r"\bPPA\b|positive percent agreement", txt_all, re.I))
                    n_npa = len(re.findall(r"\bNPA\b|negative percent agreement", txt_all, re.I))
                    n_tbl = sum(len(pg.extract_tables() or []) for pg in pdf.pages)
                pdf_audit.append({
                    "filename": fname,
                    "source_url": url,
                    "bytes": len(r.content),
                    "pages": n_pages,
                    "pdfplumber_tables_detected": n_tbl,
                    "ppa_mentions": n_ppa,
                    "npa_mentions": n_npa,
                })
                print(f"  PDF OK {fname}: {len(r.content)/1e6:.2f} MB, {n_pages} pages, {n_tbl} tables, {n_ppa} PPA hits", flush=True)
            else:
                print(f"  PDF skip {fname}: status={r.status_code} head={r.content[:16]!r}", flush=True)
        except Exception as e:
            print(f"  PDF err {fname}: {e}", flush=True)

    save_json(VAL_DIR / "pdfplumber_openaccess_validation_audit.json", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "pdfs_verified": pdf_audit,
    })
    return parsed


def fetch_ctgov_cdx_trials(pmc_articles):
    print("[3/4] Fetching ClinicalTrials.gov v2 companion diagnostic bridging trials...", flush=True)
    ncts_from_pmc = sorted({n for a in pmc_articles for n in a.get("nct_ids", [])})
    queries = [
        '"FoundationOne Liquid CDx" OR "Guardant360 CDx" OR "FoundationOne CDx"',
        '"Oncomine Dx Target Test" OR "TruSight Oncology Comprehensive" OR "cobas EGFR Mutation Test v2"',
        '"therascreen" AND "companion diagnostic"',
    ]
    studies = {}
    for q in queries:
        try:
            r = SESSION.get(
                "https://clinicaltrials.gov/api/v2/studies",
                params={"query.term": q, "pageSize": 50, "countTotal": "true"},
                timeout=30,
            )
            if r.status_code == 200:
                for st in r.json().get("studies", []):
                    nct = st.get("protocolSection", {}).get("identificationModule", {}).get("nctId", "")
                    if nct and nct not in studies:
                        ps = st.get("protocolSection", {})
                        studies[nct] = {
                            "nct_id": nct,
                            "title": ps.get("identificationModule", {}).get("briefTitle", ""),
                            "status": ps.get("statusModule", {}).get("overallStatus", ""),
                            "start_date": ps.get("statusModule", {}).get("startDateStruct", {}).get("date", ""),
                            "phase": ps.get("designModule", {}).get("phases", []),
                            "enrollment": ps.get("designModule", {}).get("enrollmentInfo", {}).get("count"),
                            "has_results": st.get("hasResults", False),
                            "conditions": ps.get("conditionsModule", {}).get("conditions", [])[:5],
                            "sponsor": ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("name", ""),
                        }
            time.sleep(0.25)
        except Exception as e:
            print(f"  CT.gov err ({q}): {e}", flush=True)

    # Also resolve top pivotal NCTs mentioned in PMC validation papers (up to 40)
    for nct in ncts_from_pmc[:40]:
        if nct in studies:
            continue
        try:
            r = SESSION.get(f"https://clinicaltrials.gov/api/v2/studies/{nct}", timeout=20)
            if r.status_code == 200:
                st = r.json()
                ps = st.get("protocolSection", {})
                studies[nct] = {
                    "nct_id": nct,
                    "title": ps.get("identificationModule", {}).get("briefTitle", ""),
                    "status": ps.get("statusModule", {}).get("overallStatus", ""),
                    "start_date": ps.get("statusModule", {}).get("startDateStruct", {}).get("date", ""),
                    "phase": ps.get("designModule", {}).get("phases", []),
                    "enrollment": ps.get("designModule", {}).get("enrollmentInfo", {}).get("count"),
                    "has_results": st.get("hasResults", False),
                    "conditions": ps.get("conditionsModule", {}).get("conditions", [])[:5],
                    "sponsor": ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("name", ""),
                    "from_pmc_linkage": True,
                }
            time.sleep(0.2)
        except Exception:
            pass

    save_json(VAL_DIR / "ctgov_v2_cdx_bridging_trials.json", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "pmc_linked_ncts_found": len(ncts_from_pmc),
        "resolved_trials_count": len(studies),
        "trials": sorted(studies.values(), key=lambda x: x["nct_id"]),
    })
    print(f"  CT.gov v2 resolved trials: {len(studies)} (PMC-linked NCTs found: {len(ncts_from_pmc)})", flush=True)


def strip_html(html: str) -> str:
    txt = re.sub(r"<script[^>]*>.*?</script>", " ", html, flags=re.S | re.I)
    txt = re.sub(r"<style[^>]*>.*?</style>", " ", txt, flags=re.S | re.I)
    txt = re.sub(r"<[^>]+>", "\n", txt)
    lines = [re.sub(r"\s+", " ", ln).strip() for ln in txt.splitlines()]
    return "\n".join(ln for ln in lines if ln)


CDX_STRICT_RE = re.compile(
    r"companion diagnostic|foundationone|guardant360|oncomine|trusight oncology|"
    r"cobas\s+egfr|cobas\s+braf|cobas\s+kras|therascreen|herceptest|pathvysion|"
    r"ventana\s+(?:her2|alk|pd-l1|mmr|mlh1|msh2|msh6|pms2|pathway|sp142|sp263|d5f3|4b5|inform|folr1)|"
    r"dako\s+(?:pd-l1|22c3|28-8|herceptest|egfr|c-kit|pharmdx|iqfish)|"
    r"agilent.*(?:pd-l1|herceptest|pharmdx|22c3|28-8|c-kit|iqfish)|"
    r"qiagen.*therascreen|vysis\s+(?:alk|her2|cll)|bracanalysis|mychoice\s+cdx|"
    r"pd-l1\s+(?:22c3|28-8|sp142|sp263)|her2.*(?:ihc|fish|ish|sish|dish|cish|assay|kit|probe)",
    re.I,
)
CDX_EXCL_RE = re.compile(
    r"covid-19|sars-cov-2|influenza|rsv|hepatitis|hiv\b|chlamydia|gonorrhea|syphilis|malaria|"
    r"blood glucose|insulin pump|pacemaker|defibrillator|ventilator|wheelchair|breast implant|"
    r"transport canada|food recall|poultry|vehicle",
    re.I,
)


def fetch_health_canada_cdx():
    print("[3b/4] Fetching Health Canada oncology CDx/IVD recalls (exact quoted terms)...", flush=True)
    hc_queries = [
        '"FoundationOne"', '"Guardant360"', '"Oncomine"', '"therascreen"', '"HercepTest"',
        '"PathVysion"', '"Ventana HER2"', '"Ventana PD-L1"', '"Ventana ALK"', '"Ventana MMR"',
        '"PD-L1 22C3"', '"PD-L1 SP142"', '"cobas EGFR"', '"cobas BRAF"', '"cobas KRAS"',
        '"Vysis ALK"', '"pharmDx"', '"TruSight Oncology"', '"companion diagnostic"', '"HER2 ISH"',
    ]
    hc_urls = set()
    for q in hc_queries:
        for page in range(0, 2):
            try:
                r = SESSION.get(
                    "https://recalls-rappels.canada.ca/en/search/site",
                    params={"search_api_fulltext": q, "page": page},
                    timeout=18,
                )
                if r.status_code != 200:
                    break
                links = re.findall(r'href="(/en/alert-recall/[^"#?]+)"', r.text)
                if not links:
                    break
                for ln in links:
                    hc_urls.add("https://recalls-rappels.canada.ca" + ln)
                if "pager__item--next" not in r.text:
                    break
                time.sleep(0.12)
            except Exception as e:
                print(f"  HC search err ({q}): {e}", flush=True)
                break

    print(f"  HC candidate URLs found: {len(hc_urls)}", flush=True)
    hc_records = []
    for idx, url in enumerate(sorted(hc_urls)[:140], 1):
        try:
            r = SESSION.get(url, timeout=18)
            if r.status_code != 200:
                continue
            html = r.text
            m_t = re.search(r"<h1[^>]*>(.*?)</h1>", html, re.S | re.I)
            title = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", m_t.group(1))).strip() if m_t else url.rsplit("/", 1)[-1]
            if CDX_EXCL_RE.search(title):
                continue
            body = strip_html(html)
            if not CDX_STRICT_RE.search(title + "\n" + body[:6500]):
                continue
            if CDX_EXCL_RE.search(title + "\n" + body[:1200]):
                continue
            dates = re.findall(r"\b(20[0-2]\d-[01]\d-[0-3]\d)\b", html)
            dt_pub = None
            for pat in [
                r"Starting date[^0-9]*([0-9]{4}-[0-9]{2}-[0-9]{2})",
                r"Date published[^0-9]*([0-9]{4}-[0-9]{2}-[0-9]{2})",
                r"Alert / Recall date[^0-9]*([0-9]{4}-[0-9]{2}-[0-9]{2})",
                r'<time[^>]+datetime="([0-9]{4}-[0-9]{2}-[0-9]{2})',
            ]:
                mm = re.search(pat, html, re.S | re.I)
                if mm:
                    dt_pub = mm.group(1)
                    break
            if not dt_pub and dates:
                dt_pub = min(dates)
            m_id = re.search(r"Identification number[^A-Z0-9]*([A-Z]{1,4}-?[0-9]{4,8}|RA-[0-9]+)", html, re.S | re.I)
            m_cls = re.search(r"Type\s+(I{1,3})\b", body)
            hc_records.append({
                "url": url,
                "title": title,
                "date": dt_pub or "",
                "all_dates_found": sorted(set(dates))[:6],
                "identification_number": m_id.group(1) if m_id else "",
                "recall_type": f"Type {m_cls.group(1)}" if m_cls else "",
                "text_excerpt": body[:4500],
            })
            time.sleep(0.1)
        except Exception as e:
            print(f"  HC detail err ({url}): {e}", flush=True)

    save_json(VAL_DIR / "health_canada_cdx_recalls.json", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "candidate_urls_checked": min(len(hc_urls), 140),
        "total_candidate_urls_found": len(hc_urls),
        "confirmed_hc_records_n": len(hc_records),
        "records": hc_records,
    })
    print(f"  Health Canada strict CDx recalls: {len(hc_records)} (checked {min(len(hc_urls), 140)}/{len(hc_urls)} URLs)", flush=True)


def write_sha256_manifest():
    print("[4/4] Re-locking SHA256SUMS.txt & raw_data_sha256.json...", flush=True)
    files, sum_lines = [], []
    for sub in (PRIM_DIR, VAL_DIR):
        for p in sorted(sub.rglob("*")):
            if p.is_file():
                h = hashlib.sha256()
                with open(p, "rb") as f:
                    for ch in iter(lambda: f.read(1 << 20), b""):
                        h.update(ch)
                d = h.hexdigest()
                rel = str(p.relative_to(RAW_DIR))
                files.append({"relative_path": rel, "bytes": p.stat().st_size, "sha256": d})
                sum_lines.append(f"{d}  {rel}")
    (RAW_DIR / "SHA256SUMS.txt").write_text("\n".join(sum_lines) + "\n", encoding="utf-8")
    manifest = {
        "study": "FDA Oncology Companion Diagnostics Lifecycle Audit",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "file_count": len(files),
        "total_bytes": sum(x["bytes"] for x in files),
        "files": files,
    }
    save_json(RAW_DIR / "DATA_MANIFEST_STAGE1.json", manifest)
    save_json(VER_DIR / "raw_data_sha256.json", manifest)
    print(f"[SHA-256] Locked {len(files)} files ({manifest['total_bytes']/1e6:.2f} MB) -> SHA256SUMS.txt & raw_data_sha256.json", flush=True)


if __name__ == "__main__":
    fetch_ivd_baseline_and_denovo()
    pmc_articles = fetch_pmc_validation_corpus()
    fetch_ctgov_cdx_trials(pmc_articles)
    fetch_health_canada_cdx()
    write_sha256_manifest()
