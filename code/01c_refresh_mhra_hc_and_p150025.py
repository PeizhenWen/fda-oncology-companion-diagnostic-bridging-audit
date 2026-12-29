#!/usr/bin/env python3
"""
Stage 1C: Precision Refresh of UK MHRA FSNs (strictly medical_safety_alert),
Health Canada Oncology CDx Recalls, and P150025 Original Approval Resolution.
Uses bounded concurrency (5 workers) for crisp polite fetching, then locks SHA-256.
"""
import hashlib
import json
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import requests

BASE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = BASE_DIR / "_WORK" / "01_raw_data"
PRIM_DIR = RAW_DIR / "primary"
VAL_DIR = RAW_DIR / "validation"
VER_DIR = BASE_DIR / "_WORK" / "06_verification"

HEADERS = {"User-Agent": "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AcademicCDxRegulatoryAudit/1.0"}


def save_json(path: Path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False), encoding="utf-8")


def strip_html(html: str) -> str:
    txt = re.sub(r"<script[^>]*>.*?</script>", " ", html, flags=re.S | re.I)
    txt = re.sub(r"<style[^>]*>.*?</style>", " ", txt, flags=re.S | re.I)
    txt = re.sub(r"<[^>]+>", "\n", txt)
    lines = [re.sub(r"\s+", " ", ln).strip() for ln in txt.splitlines()]
    return "\n".join(ln for ln in lines if ln)


CDX_STRICT_RE = re.compile(
    r"companion diagnostic|foundationone|guardant360|oncomine|trusight oncology|"
    r"cobas\s+egfr|cobas\s+braf|cobas\s+kras|therascreen|herceptest|pathvysion|"
    r"ventana\s+(?:her2|alk|pd-l1|mmr|mlh1|msh2|msh6|pms2|pathway|sp142|sp263|d5f3|4b5|inform|folr1|bench)|"
    r"dako\s+(?:pd-l1|22c3|28-8|herceptest|egfr|c-kit|pharmdx|iqfish)|"
    r"agilent.*(?:pd-l1|herceptest|pharmdx|22c3|28-8|c-kit|iqfish)|"
    r"qiagen.*therascreen|vysis\s+(?:alk|her2|cll)|bracanalysis|mychoice\s+cdx|"
    r"pd-l1\s+(?:22c3|28-8|sp142|sp263)|her2.*(?:ihc|fish|ish|sish|dish|cish|assay|kit|probe|4b5)|"
    r"alk\s+(?:d5f3|fish|break\s+apart)|brca1/2.*cdx|kras\s+rgq|egfr\s+rgq|pik3ca\s+rgq|"
    r"bond\s+oracle\s+her2|in-situ\s+hybridization.*her2|inform\s+her2",
    re.I,
)
CDX_EXCL_RE = re.compile(
    r"nobel\s+biocare|dental|implant|orthopaedic|covid-19|sars-cov-2|influenza|rsv|"
    r"hepatitis|hiv\b|chlamydia|gonorrhea|syphilis|malaria|blood glucose|insulin pump|"
    r"pacemaker|defibrillator|ventilator|wheelchair|transport canada|food recall|poultry|vehicle",
    re.I,
)


def fetch_uk_doc(item):
    try:
        rc = requests.get("https://www.gov.uk/api/content" + item["link"], headers=HEADERS, timeout=12)
        if rc.status_code != 200:
            return None
        cd = rc.json()
        pub_date = (cd.get("first_published_at") or cd.get("public_updated_at") or item["public_timestamp"])[:10]
        body_html = cd.get("details", {}).get("body", "")
        body_txt = strip_html(body_html) if isinstance(body_html, str) else ""
        return item, pub_date, body_txt
    except Exception:
        return None


def refresh_uk_mhra():
    print("[1/3] Refreshing UK MHRA medical_safety_alert CDx/IVD FSNs...", flush=True)
    queries = [
        "therascreen", "HercepTest", "PathVysion", "cobas EGFR", "cobas BRAF", "cobas KRAS",
        "Ventana HER2", "Ventana PD-L1", "Ventana ALK", "Ventana MMR", "PD-L1", "HER2",
        "pharmDx", "Dako", "Vysis", "Oncomine", "FoundationOne", "Guardant360", "TruSight",
        "companion diagnostic", "Agilent PD-L1", "Qiagen KRAS", "Qiagen EGFR", "Qiagen PIK3CA",
    ]
    uk_items = {}
    for q in queries:
        try:
            r = requests.get(
                "https://www.gov.uk/api/search.json",
                params={"q": q, "count": 100, "filter_content_store_document_type": "medical_safety_alert"},
                headers=HEADERS, timeout=12,
            )
            if r.status_code != 200:
                continue
            for rec in r.json().get("results", []):
                link = rec.get("link") or ""
                if link and link not in uk_items:
                    uk_items[link] = {
                        "link": link,
                        "url": "https://www.gov.uk" + link,
                        "title": rec.get("title") or "",
                        "public_timestamp": rec.get("public_timestamp") or "",
                        "format": rec.get("format") or rec.get("content_store_document_type") or "",
                    }
        except Exception:
            pass

    print(f"  Candidate MHRA medical_safety_alert docs: {len(uk_items)}", flush=True)
    fsn_entries, docs_with_hits = [], []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(fetch_uk_doc, item) for item in sorted(uk_items.values(), key=lambda x: x["link"])]
        for f in as_completed(futs):
            res = f.result()
            if not res:
                continue
            item, pub_date, body_txt = res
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
                if CDX_STRICT_RE.search(combo) and not CDX_EXCL_RE.search(item["title"] + " " + body_txt[:600]):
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

    seen, dedup = set(), []
    for e in sorted(fsn_entries, key=lambda x: (x["pub_date"], x["mhra_ref"])):
        k = (e["pub_date"], e["mhra_ref"], e["entry_text"][:90].lower())
        if k not in seen:
            seen.add(k)
            dedup.append(e)

    save_json(VAL_DIR / "uk_mhra_cdx_fsns.json", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "candidate_docs_checked": len(uk_items),
        "confirmed_mhra_docs_n": len(docs_with_hits),
        "confirmed_cdx_fsn_entries_n": len(dedup),
        "fsn_entries": dedup,
        "documents": sorted(docs_with_hits, key=lambda x: x["link"]),
    })
    print(f"  UK MHRA strict CDx FSNs: {len(dedup)} entries across {len(docs_with_hits)} docs", flush=True)
    for e in dedup:
        print(f"    UK: {e['pub_date']} | {e['mhra_ref']} | {e['entry_text'][:95]}", flush=True)


def fetch_hc_detail(url):
    try:
        r = requests.get(url, headers=HEADERS, timeout=12)
        if r.status_code != 200:
            return None
        html = r.text
        m_t = re.search(r"<h1[^>]*>(.*?)</h1>", html, re.S | re.I)
        title = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", m_t.group(1))).strip() if m_t else url.rsplit("/", 1)[-1]
        if CDX_EXCL_RE.search(title):
            return None
        body = strip_html(html)
        if not CDX_STRICT_RE.search(title + "\n" + body[:6500]):
            return None
        if CDX_EXCL_RE.search(title + "\n" + body[:1200]):
            return None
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
        return {
            "url": url,
            "title": title,
            "date": dt_pub or "",
            "all_dates_found": sorted(set(dates))[:6],
            "identification_number": m_id.group(1) if m_id else "",
            "recall_type": f"Type {m_cls.group(1)}" if m_cls else "",
            "text_excerpt": body[:4500],
        }
    except Exception:
        return None


def refresh_health_canada():
    print("[2/3] Refreshing Health Canada oncology CDx recalls...", flush=True)
    hc_queries = [
        "therascreen", "HercepTest", "PathVysion", "cobas EGFR", "cobas BRAF", "cobas KRAS",
        "Ventana HER2", "Ventana PD-L1", "Ventana ALK", "Ventana MMR", "PD-L1 22C3",
        "PD-L1 SP142", "Vysis ALK", "pharmDx", "Oncomine", "FoundationOne", "Guardant360",
        "TruSight Oncology", "HER2 FISH", "HER2 ISH", "HER2 IHC", "Ventana", "Dako",
    ]
    hc_urls = set()
    for q in hc_queries:
        try:
            r = requests.get(
                "https://recalls-rappels.canada.ca/en/search/site",
                params={"search_api_fulltext": q, "f[0]": "category:144", "page": 0},
                headers=HEADERS, timeout=12,
            )
            if r.status_code == 200:
                for ln in re.findall(r'href="(/en/alert-recall/[^"#?]+)"', r.text):
                    hc_urls.add("https://recalls-rappels.canada.ca" + ln)
        except Exception:
            pass

    print(f"  HC Medical Device candidate URLs: {len(hc_urls)}", flush=True)
    hc_records = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(fetch_hc_detail, u) for u in sorted(hc_urls)[:200]]
        for f in as_completed(futs):
            rec = f.result()
            if rec:
                hc_records.append(rec)
    hc_records.sort(key=lambda x: (x["date"], x["title"]))

    save_json(VAL_DIR / "health_canada_cdx_recalls.json", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "candidate_urls_checked": min(len(hc_urls), 200),
        "total_candidate_urls_found": len(hc_urls),
        "confirmed_hc_records_n": len(hc_records),
        "records": hc_records,
    })
    print(f"  Health Canada strict CDx recalls: {len(hc_records)}", flush=True)
    for rec in hc_records:
        print(f"    HC: {rec['date']} | {rec['identification_number']} | {rec['recall_type']} | {rec['title'][:85]}", flush=True)


def fetch_p150025_original():
    print("[3/3] Checking P150025 original PMA approval across all openFDA product codes...", flush=True)
    r = requests.get("https://api.fda.gov/device/pma.json", params={"search": 'pma_number:"P150025"', "limit": 50}, headers=HEADERS, timeout=15)
    res = r.json().get("results", []) if r.status_code == 200 else []
    save_json(PRIM_DIR / "openfda_p150025_all_codes_check.json", {
        "fetched_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "count": len(res),
        "results": res,
    })
    for x in res:
        if not x.get("supplement_number"):
            print(f"  P150025 ORIG FOUND: code={x.get('product_code')} date={x.get('decision_date')} name={x.get('trade_name')}", flush=True)


def rehash_manifest():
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
    refresh_uk_mhra()
    refresh_health_canada()
    fetch_p150025_original()
    rehash_manifest()
