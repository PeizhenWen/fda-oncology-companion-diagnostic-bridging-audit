#!/usr/bin/env python3
"""
Stage 1A: Complete 100% Real Open Public Regulatory Data Acquisition — FDA Oncology Companion Diagnostics Lifecycle Audit
Pan-Cancer FDA Companion Diagnostics (CDx) & Liquid Biopsy ctDNA NGS (1998-2026)

14 Disjoint Oncology CDx Product Codes (0% overlap with Batch 1 [50+11], B15/B16 [21], P11 [6], P12 [8]):
  PQP, OWD, PLS, MVC, NYQ, MVD, PJG, QNH, NKF, OWE, PKW, NQF, PNK, PZM

100% Sanctioned Instant-Open Official APIs (ZERO WAF bypass; HTTP 401 on accessdata.fda.gov respected):
  1. US openFDA device/classification (all 14 codes)
  2. US openFDA device/pma complete paginated census (all 956 PMA original + supplement records)
  3. US openFDA device/510k complete paginated census (all 9 Class II PZM NGS tumor profiling clearances)
  4. US openFDA device/recall complete census (all 48 FDA CDx recalls) + device/enforcement linkage (Class I/II/III, quantity)
  5. US openFDA non-oncology IVD recall root-cause baseline (openFDA count aggregations across CH/HE/MI/IM/PA IVD specialties)
  6. US openFDA device/event (MAUDE) complete census (all 247 MDRs with full event/manufacturer narratives)
  7. US openFDA drug/drugsfda & drug/label (SPL) linked targeted/immunotherapy therapeutic approvals & CDx labeling
  8. UK MHRA GOV.UK Search & Content API full-body oncology CDx/IVD Field Safety Notices
  9. Health Canada Medical Device Recalls portal strict oncology CDx/IVD recall records
"""
import gzip
import hashlib
import json
import re
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import requests

BASE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = BASE_DIR / "_WORK" / "01_raw_data"
PRIM_DIR = RAW_DIR / "primary"
VAL_DIR = RAW_DIR / "validation"
VER_DIR = BASE_DIR / "_WORK" / "06_verification"
for d in (PRIM_DIR, VAL_DIR, VER_DIR):
    d.mkdir(parents=True, exist_ok=True)

P10_14_CODES = [
    "PQP", "OWD", "PLS", "MVC", "NYQ", "MVD", "PJG",
    "QNH", "NKF", "OWE", "PKW", "NQF", "PNK", "PZM",
]

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AcademicCDxRegulatoryAudit/1.0"})


def save_json(path: Path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False), encoding="utf-8")


def save_gz(path: Path, obj):
    with gzip.open(path, "wt", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False)


def strip_html(html: str) -> str:
    txt = re.sub(r"<script[^>]*>.*?</script>", " ", html, flags=re.S | re.I)
    txt = re.sub(r"<style[^>]*>.*?</style>", " ", txt, flags=re.S | re.I)
    txt = re.sub(r"<[^>]+>", "\n", txt)
    lines = [re.sub(r"\s+", " ", ln).strip() for ln in txt.splitlines()]
    return "\n".join(ln for ln in lines if ln)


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
                print(f"  [FDA ERR] {endpoint} {params}: {e}", flush=True)
                return None
            time.sleep(2.0 * (att + 1))
    return None


def fda_paginate(endpoint: str, search: str, max_records: int = 2000):
    d0 = fda_get(endpoint, {"search": search, "limit": 1})
    if not d0:
        return [], 0, ""
    tot = int(d0.get("meta", {}).get("results", {}).get("total", 0))
    lu = d0.get("meta", {}).get("last_updated", "")
    cap = min(tot, max_records)
    out = []
    skip = 0
    while skip < cap:
        batch = min(100, cap - skip)
        d = fda_get(endpoint, {"search": search, "limit": batch, "skip": skip})
        if not d or not d.get("results"):
            break
        out.extend(d["results"])
        skip += len(d["results"])
    return out, tot, lu


def fetch_openfda_core():
    q_codes = " OR ".join(P10_14_CODES)
    print("[1/7] Fetching openFDA device/classification for 14 CDx codes...", flush=True)
    cls_recs, cls_tot, cls_lu = fda_paginate("device/classification", f"product_code:({q_codes})", 50)
    save_json(PRIM_DIR / "openfda_cdx_classification_14codes.json", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "last_updated": cls_lu,
        "codes": P10_14_CODES,
        "total_reported": cls_tot,
        "count_fetched": len(cls_recs),
        "results": cls_recs,
    })
    print(f"  Classification: {len(cls_recs)}/{cls_tot} (last_updated={cls_lu})", flush=True)

    print("[2/7] Fetching openFDA device/pma complete census (all 14 codes)...", flush=True)
    pma_recs, pma_tot, pma_lu = fda_paginate("device/pma", f"product_code:({q_codes})", 2000)
    uniq_pmas = sorted({r.get("pma_number", "") for r in pma_recs if r.get("pma_number")})
    save_gz(PRIM_DIR / "openfda_cdx_pma_full.json.gz", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "last_updated": pma_lu,
        "codes": P10_14_CODES,
        "total_reported": pma_tot,
        "count_fetched": len(pma_recs),
        "unique_original_pmas": len(uniq_pmas),
        "results": pma_recs,
    })
    print(f"  PMA: {len(pma_recs)}/{pma_tot} records, {len(uniq_pmas)} unique original PMAs (last_updated={pma_lu})", flush=True)

    print("[3/7] Fetching openFDA device/510k complete census (all 14 codes)...", flush=True)
    k510_recs, k510_tot, k510_lu = fda_paginate("device/510k", f"product_code:({q_codes})", 200)
    save_json(PRIM_DIR / "openfda_cdx_510k_full.json", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "last_updated": k510_lu,
        "codes": P10_14_CODES,
        "total_reported": k510_tot,
        "count_fetched": len(k510_recs),
        "results": k510_recs,
    })
    print(f"  510(k): {len(k510_recs)}/{k510_tot} records (last_updated={k510_lu})", flush=True)

    print("[4/7] Fetching openFDA device/recall complete census & enforcement linkage...", flush=True)
    rec_recs, rec_tot, rec_lu = fda_paginate("device/recall", f"product_code:({q_codes})", 500)
    # Link official Class I/II/III & quantity from device/enforcement via res_event_number
    res_nums = sorted({r.get("res_event_number", "") for r in rec_recs if r.get("res_event_number")})
    enf_by_event = {}
    for rn in res_nums:
        de = fda_get("device/enforcement", {"search": f'event_id:"{rn}"', "limit": 20})
        if de and de.get("results"):
            enf_by_event[rn] = de["results"]
    save_json(PRIM_DIR / "openfda_cdx_recalls_full.json", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "last_updated": rec_lu,
        "codes": P10_14_CODES,
        "total_reported": rec_tot,
        "count_fetched": len(rec_recs),
        "enforcement_linked_events": len(enf_by_event),
        "results": rec_recs,
        "enforcement_by_event_id": enf_by_event,
    })
    print(f"  Recalls: {len(rec_recs)}/{rec_tot} records; Enforcement linked events: {len(enf_by_event)}/{len(res_nums)}", flush=True)

    # Non-oncology IVD recall root-cause baseline (openFDA official count aggregation!)
    print("[5/7] Fetching openFDA non-oncology IVD recall root-cause baseline...", flush=True)
    ivd_specs = ["CH", "HE", "MI", "IM", "PA"]
    ivd_baseline = {}
    for sp in ivd_specs:
        d_tot = fda_get("device/recall", {"search": f"openfda.medical_specialty:{sp}", "limit": 1})
        d_rc = fda_get("device/recall", {"search": f"openfda.medical_specialty:{sp}", "count": "root_cause_description.exact", "limit": 100})
        ivd_baseline[sp] = {
            "total_recalls": int(d_tot["meta"]["results"]["total"]) if d_tot else 0,
            "root_causes": d_rc.get("results", []) if d_rc else [],
        }
    # Also fetch openFDA overall PMA recall root causes for all Class III PMAs vs IVD
    d_ivd_all = fda_get("device/recall", {"search": "openfda.medical_specialty:(CH OR HE OR MI OR IM OR PA)", "limit": 1})
    d_ivd_rc = fda_get("device/recall", {"search": "openfda.medical_specialty:(CH OR HE OR MI OR IM OR PA)", "count": "root_cause_description.exact", "limit": 100})
    d_ivd_yr = fda_get("device/recall", {"search": "openfda.medical_specialty:(CH OR HE OR MI OR IM OR PA)", "count": "event_date_initiated", "limit": 1000})
    # Also fetch overall IVD MAUDE total vs recall total for structural blind-spot comparison!
    d_ivd_maude = fda_get("device/event", {"search": "device.openfda.medical_specialty_description:(Chemistry OR Hematology OR Microbiology OR Immunology OR Pathology)", "limit": 1})
    save_json(PRIM_DIR / "openfda_ivd_baseline_calibration.json", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "ivd_specialties": ivd_specs,
        "pooled_ivd_recall_total": int(d_ivd_all["meta"]["results"]["total"]) if d_ivd_all else 0,
        "pooled_ivd_root_causes": d_ivd_rc.get("results", []) if d_ivd_rc else [],
        "pooled_ivd_maude_total": int(d_ivd_maude["meta"]["results"]["total"]) if d_ivd_maude else 0,
        "by_specialty": ivd_baseline,
        "pooled_ivd_recall_dates_n": len(d_ivd_yr.get("results", [])) if d_ivd_yr else 0,
    })
    print(f"  IVD Baseline: pooled recalls={ivd_baseline and (int(d_ivd_all['meta']['results']['total']) if d_ivd_all else 0)}, pooled MAUDE={int(d_ivd_maude['meta']['results']['total']) if d_ivd_maude else 0}", flush=True)

    print("[6/7] Fetching openFDA device/event (MAUDE) complete census (all 14 codes)...", flush=True)
    evt_recs, evt_tot, evt_lu = fda_paginate("device/event", f"device.device_report_product_code:({q_codes})", 1000)
    save_gz(PRIM_DIR / "openfda_cdx_maude_full.json.gz", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "last_updated": evt_lu,
        "codes": P10_14_CODES,
        "total_reported": evt_tot,
        "count_fetched": len(evt_recs),
        "results": evt_recs,
    })
    print(f"  MAUDE: {len(evt_recs)}/{evt_tot} MDRs (last_updated={evt_lu})", flush=True)
    return pma_recs, rec_recs


def fetch_linked_drugs_and_spl():
    print("[7/7] Fetching openFDA Drugs@FDA & SPL companion diagnostic labels...", flush=True)
    # Core FDA CDx-linked targeted and immunotherapy drugs across pan-cancer CDx landscape
    CDX_DRUGS = [
        "trastuzumab", "pertuzumab", "ado-trastuzumab emtansine", "fam-trastuzumab deruxtecan",
        "osimertinib", "erlotinib", "gefitinib", "afatinib", "dacomitinib", "amivantamab", "lazertinib",
        "sotorasib", "adagrasib", "crizotinib", "alectinib", "brigatinib", "lorlatinib", "ceritinib",
        "entrectinib", "larotrectinib", "repotrectinib", "selpercatinib", "pralsetinib",
        "capmatinib", "tepotinib", "dabrafenib", "trametinib", "vemurafenib", "cobimetinib",
        "encorafenib", "binimetinib", "olaparib", "rucaparib", "niraparib", "talazoparib",
        "alpelisib", "capivasertib", "elacestrant", "inavolisib",
        "pembrolizumab", "nivolumab", "atezolizumab", "durvalumab", "cemiplimab", "dostarlimab",
        "cetuximab", "panitumumab", "imatinib", "pemigatinib", "futibatinib", "erdafitinib",
        "ivosidenib", "enasidenib", "midostaurin", "gilteritinib", "quizartinib", "venetoclax",
        "mirvetuximab soravtansine", "zolbetuximab", "zenocutuzumab", "tucatinib", "neratinib", "lapatinib",
    ]
    drugs_out = {}
    for dg in CDX_DRUGS:
        res = fda_get("drug/drugsfda", {"search": f'openfda.generic_name:"{dg}"', "limit": 20})
        if not res or not res.get("results"):
            res = fda_get("drug/drugsfda", {"search": f'products.active_ingredients.name:"{dg}"', "limit": 20})
        if res and res.get("results"):
            # Extract earliest original NDA/BLA approval date
            orig_dates = []
            app_nums = []
            brand_names = set()
            for app in res["results"]:
                an = app.get("application_number", "")
                if an.startswith(("NDA", "BLA")):
                    app_nums.append(an)
                    for bn in app.get("openfda", {}).get("brand_name", []):
                        brand_names.add(bn)
                    for sub in app.get("submissions", []):
                        if sub.get("submission_type") == "ORIG" and sub.get("submission_status") == "AP":
                            dt = sub.get("submission_status_date", "")
                            if dt:
                                orig_dates.append(dt)
            drugs_out[dg] = {
                "application_numbers": sorted(set(app_nums)),
                "brand_names": sorted(brand_names)[:8],
                "earliest_orig_approval": min(orig_dates) if orig_dates else "",
                "all_orig_dates": sorted(set(orig_dates)),
            }

    # Also query openFDA SPL drug labels mentioning companion diagnostic / positive percent agreement
    spl_cdx_recs, spl_tot, spl_lu = fda_paginate(
        "drug/label",
        '("companion diagnostic" OR "FoundationOne" OR "Guardant360" OR "Oncomine Dx" OR "therascreen" OR "cobas EGFR" OR "HercepTest") AND openfda.application_number:(NDA* OR BLA*)',
        400,
    )
    # Trim SPL payload to relevant sections to keep disk clean & concise
    spl_slim = []
    seen_app = set()
    for r in spl_cdx_recs:
        apps = r.get("openfda", {}).get("application_number", [])
        app_id = sorted([a for a in apps if a.startswith(("NDA", "BLA"))])[0] if any(a.startswith(("NDA", "BLA")) for a in apps) else r.get("set_id", "")
        if app_id in seen_app:
            continue
        seen_app.add(app_id)
        spl_slim.append({
            "application_number": app_id,
            "brand_name": r.get("openfda", {}).get("brand_name", [])[:3],
            "generic_name": r.get("openfda", {}).get("generic_name", [])[:3],
            "effective_time": r.get("effective_time", ""),
            "indications_and_usage": (" ".join(r.get("indications_and_usage", [])))[:3500],
            "dosage_and_administration": (" ".join(r.get("dosage_and_administration", [])))[:2500],
            "clinical_studies": (" ".join(r.get("clinical_studies", [])))[:6000],
        })

    save_json(VAL_DIR / "openfda_drugsfda_cdx_linkage.json", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "queried_drugs": len(CDX_DRUGS),
        "resolved_drugs": len(drugs_out),
        "drugs": drugs_out,
    })
    save_gz(VAL_DIR / "openfda_spl_cdx_labels.json.gz", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "last_updated": spl_lu,
        "total_reported": spl_tot,
        "dedup_originator_labels": len(spl_slim),
        "results": spl_slim,
    })
    print(f"  Drugs@FDA resolved: {len(drugs_out)}/{len(CDX_DRUGS)}; Dedup SPL labels: {len(spl_slim)} (total reported {spl_tot})", flush=True)


CDX_STRICT_RE = re.compile(
    r"companion diagnostic|foundationone|guardant360|oncomine|trusight oncology|"
    r"cobas\s+egfr|cobas\s+braf|cobas\s+kras|therascreen|herceptest|pathvysion|"
    r"ventana\s+(?:her2|alk|pd-l1|mmr|mlh1|msh2|msh6|pms2|pathway|sp142|sp263|d5f3|4b5|inform|folr1)|"
    r"dako\s+(?:pd-l1|22c3|28-8|herceptest|egfr|c-kit|pharmdx|omn|iqfish)|"
    r"agilent.*(?:pd-l1|herceptest|pharmdx|22c3|28-8|c-kit|iqfish)|"
    r"roche.*(?:cobas egfr|cobas braf|cobas kras|ventana.*her2|ventana.*pd-l1|ventana.*alk|ventana.*mmr)|"
    r"qiagen.*therascreen|vysis\s+(?:alk|her2|cll)|bracanalysis|mychoice\s+cdx|"
    r"abbott.*(?:pathvysion|vysis alk|realtime idh)|leica.*bond.*(?:her2|mmr|er|pr)|"
    r"biocare|msk-impact|omniseq|x1\s+cdx|tempus\s+xt|caris.*mi\s+cancer|"
    r"next[- ]generation sequencing.*(?:oncology|tumor|tumour|cancer|ctdna|liquid biopsy)|"
    r"pd-l1\s+(?:22c3|28-8|sp142|sp263)|her2.*(?:ihc|fish|ish|sish|dish|cish|assay|kit|probe)",
    re.I,
)
CDX_EXCL_RE = re.compile(
    r"covid-19|sars-cov-2|influenza|rsv|hepatitis|hiv\b|chlamydia|gonorrhea|syphilis|malaria|"
    r"blood glucose|insulin pump|pacemaker|defibrillator|ventilator|wheelchair|breast implant|"
    r"transport canada|food recall|poultry|vehicle",
    re.I,
)


def fetch_uk_mhra_and_health_canada():
    print("[EXT 1/2] Fetching UK MHRA GOV.UK oncology CDx/IVD Field Safety Notices...", flush=True)
    uk_queries = [
        ("companion diagnostic", None),
        ("FoundationOne", None),
        ("Guardant360", None),
        ("Oncomine", None),
        ("therascreen", None),
        ("HercepTest", None),
        ("PathVysion", None),
        ("Ventana HER2", None),
        ("Ventana PD-L1", None),
        ("Ventana ALK", None),
        ("PD-L1 22C3", None),
        ("PD-L1 SP142", None),
        ("cobas EGFR", None),
        ("cobas BRAF", None),
        ("cobas KRAS", None),
        ("Vysis ALK", None),
        ("pharmDx", None),
        ("TruSight Oncology", None),
        ("Ventana MMR", None),
        ("HER2 FISH", "medical_safety_alert"),
    ]
    uk_items = {}
    for q, dt in uk_queries:
        params = {"q": q, "count": 100}
        if dt:
            params["filter_content_store_document_type"] = dt
        try:
            r = SESSION.get("https://www.gov.uk/api/search.json", params=params, timeout=25)
            if r.status_code != 200:
                continue
            for rec in r.json().get("results", []):
                link = rec.get("link") or ""
                if not link:
                    continue
                if link not in uk_items:
                    uk_items[link] = {
                        "link": link,
                        "url": "https://www.gov.uk" + link,
                        "title": rec.get("title") or "",
                        "description": rec.get("description") or "",
                        "public_timestamp": rec.get("public_timestamp") or "",
                        "format": rec.get("format") or rec.get("content_store_document_type") or "",
                        "organisations": [o.get("slug", "") for o in rec.get("organisations", []) if isinstance(o, dict)],
                        "matched_queries": [q],
                    }
                else:
                    uk_items[link]["matched_queries"].append(q)
            time.sleep(0.12)
        except Exception as e:
            print(f"  UK search err ({q}): {e}", flush=True)

    fsn_entries = []
    docs_with_hits = []
    for link, item in sorted(uk_items.items()):
        orgs = item["organisations"]
        is_mhra = any("medicines-and-healthcare-products-regulatory-agency" in o for o in orgs) or item["format"] in ("medical_safety_alert", "drug_safety_update")
        if not is_mhra:
            continue
        try:
            rc = SESSION.get("https://www.gov.uk/api/content" + link, timeout=20)
            if rc.status_code != 200:
                continue
            cd = rc.json()
            pub_date = (cd.get("first_published_at") or cd.get("public_updated_at") or item["public_timestamp"])[:10]
            body_html = cd.get("details", {}).get("body", "")
            body_txt = strip_html(body_html) if isinstance(body_html, str) else ""
            time.sleep(0.12)
        except Exception:
            continue

        parts = re.split(r"(?=MHRA reference:)", body_txt, flags=re.I)
        matched_blocks = []
        if len(parts) > 1:
            for blk in parts:
                if CDX_STRICT_RE.search(blk) and not CDX_EXCL_RE.search(blk[:400]):
                    lines = [ln for ln in blk.splitlines() if ln.strip()]
                    head = " | ".join(lines[:10])
                    m_ref = re.search(r"MHRA reference:\s*([A-Za-z0-9/\- ]+?)(?:\n|$)", blk, re.I)
                    fsn_entries.append({
                        "pub_date": pub_date,
                        "doc_title": item["title"],
                        "url": item["url"],
                        "mhra_ref": m_ref.group(1).strip() if m_ref else "",
                        "entry_text": head[:700],
                    })
                    matched_blocks.append(head[:700])
        else:
            combo = item["title"] + " " + body_txt
            if CDX_STRICT_RE.search(combo) and not CDX_EXCL_RE.search(item["title"]):
                fsn_entries.append({
                    "pub_date": pub_date,
                    "doc_title": item["title"],
                    "url": item["url"],
                    "mhra_ref": "",
                    "entry_text": (item["title"] + " | " + body_txt[:600]),
                })
                matched_blocks.append(body_txt[:600])

        if matched_blocks:
            item["first_published_at"] = pub_date
            item["matched_fsn_blocks"] = matched_blocks
            docs_with_hits.append(item)

    seen = set()
    dedup_fsns = []
    for e in sorted(fsn_entries, key=lambda x: (x["pub_date"], x["mhra_ref"])):
        k = (e["pub_date"], e["mhra_ref"], e["entry_text"][:90].lower())
        if k not in seen:
            seen.add(k)
            dedup_fsns.append(e)

    save_json(VAL_DIR / "uk_mhra_cdx_fsns.json", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "candidate_items_checked": len(uk_items),
        "confirmed_mhra_docs_n": len(docs_with_hits),
        "confirmed_cdx_fsn_entries_n": len(dedup_fsns),
        "fsn_entries": dedup_fsns,
        "documents": docs_with_hits,
    })
    print(f"  UK MHRA CDx FSNs: {len(dedup_fsns)} entries across {len(docs_with_hits)} docs (checked {len(uk_items)})", flush=True)

    print("[EXT 2/2] Fetching Health Canada oncology CDx/IVD recalls...", flush=True)
    hc_queries = [
        "FoundationOne", "Guardant360", "Oncomine", "therascreen", "HercepTest",
        "PathVysion", "Ventana HER2", "Ventana PD-L1", "Ventana ALK", "Ventana MMR",
        "PD-L1 22C3", "PD-L1 SP142", "cobas EGFR", "cobas BRAF", "cobas KRAS",
        "Vysis ALK", "pharmDx", "TruSight Oncology", "companion diagnostic",
        "Agilent PD-L1", "Dako HER2", "Roche Ventana", "HER2 ISH",
    ]
    hc_urls = set()
    for q in hc_queries:
        for page in range(0, 3):
            try:
                r = SESSION.get(
                    "https://recalls-rappels.canada.ca/en/search/site",
                    params={"search_api_fulltext": q, "page": page},
                    timeout=25,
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
                time.sleep(0.18)
            except Exception as e:
                print(f"  HC search err ({q} p{page}): {e}", flush=True)
                break

    hc_records = []
    for url in sorted(hc_urls):
        try:
            r = SESSION.get(url, timeout=25)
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
            time.sleep(0.15)
        except Exception as e:
            print(f"  HC detail err ({url}): {e}", flush=True)

    save_json(VAL_DIR / "health_canada_cdx_recalls.json", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "candidate_urls_checked": len(hc_urls),
        "confirmed_hc_records_n": len(hc_records),
        "records": hc_records,
    })
    print(f"  Health Canada CDx recalls: {len(hc_records)} (from {len(hc_urls)} URLs)", flush=True)


def write_sha256_manifest():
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
    fetch_openfda_core()
    fetch_linked_drugs_and_spl()
    fetch_uk_mhra_and_health_canada()
    write_sha256_manifest()
