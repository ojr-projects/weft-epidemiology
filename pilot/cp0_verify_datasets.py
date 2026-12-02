#!/usr/bin/env python3
"""CP0 live dataset verification script for WEFT-Epidemiology (META_PLAN §3.7.5).

Probes live public APIs/endpoints (EMBL-EBI FTP, Zenodo REST API, GitHub REST API,
Figshare HTTP HEAD) to verify:
  - Accession resolution, file lists, exact byte sizes, and transfer speeds
  - Headers / schemas of non-vault DEV/VAL_DEV files (VAULT_FINAL files are NEVER opened!)
  - Availability of genome-wide core SNPs / kinship / phylogenies for K_LRO
  - Whether conditional S. pneumoniae meets the < 15 GB direct-download budget

Writes:
  - results/cp0_dataset_verification.json
  - results/cp0_dataset_verification.md
"""

from __future__ import annotations

import gzip
import io
import json
import re
import ssl
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO_ROOT / "results"
OUT_JSON = RESULTS_DIR / "cp0_dataset_verification.json"
OUT_MD = RESULTS_DIR / "cp0_dataset_verification.md"

USER_AGENT = "weft-epidemiology-cp0-verify/1.0 (https://github.com/ojr-projects/weft-epidemiology)"
TIMEOUT_SEC = 12
SAMPLE_BYTES = 131072

# First-line vault exclusion guard: VAULT_FINAL files are NEVER opened for content inspection
VAULT_URL_PATTERNS = ("14091179", "pyseer_tutorial")


def _ctx() -> ssl.SSLContext:
    return ssl.create_default_context()


def _get_json(url: str) -> dict[str, Any]:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
    t0 = time.monotonic()
    with urllib.request.urlopen(req, timeout=TIMEOUT_SEC, context=_ctx()) as resp:
        data = resp.read()
        dt = time.monotonic() - t0
        return {
            "ok": True,
            "status": resp.status,
            "url": resp.geturl(),
            "elapsed_s": round(dt, 3),
            "json": json.loads(data.decode("utf-8", errors="replace")),
        }


def _head_or_range(url: str, probe_bytes: int = SAMPLE_BYTES, is_vault: bool = False) -> dict[str, Any]:
    # First-line vault guard: never read content of VAULT_FINAL files
    if is_vault or any(pat in url for pat in VAULT_URL_PATTERNS):
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
        t0 = time.monotonic()
        with urllib.request.urlopen(req, timeout=TIMEOUT_SEC, context=_ctx()) as resp:
            dt = time.monotonic() - t0
            cl = resp.headers.get("Content-Length")
            return {
                "ok": True,
                "vault_sealed": True,
                "status": resp.status,
                "final_url": resp.geturl(),
                "content_length": int(cl) if cl and cl.isdigit() else None,
                "size_mb": round(int(cl) / (1024 * 1024), 3) if cl and cl.isdigit() else None,
                "elapsed_s": round(dt, 3),
            }

    req = urllib.request.Request(
        url,
        headers={"User-Agent": USER_AGENT, "Range": f"bytes=0-{probe_bytes - 1}"},
    )
    t0 = time.monotonic()
    with urllib.request.urlopen(req, timeout=TIMEOUT_SEC, context=_ctx()) as resp:
        raw = resp.read(probe_bytes)
        dt = max(time.monotonic() - t0, 1e-6)
        cr = resp.headers.get("Content-Range", "")
        cl = resp.headers.get("Content-Length")
        total_bytes = None
        m = re.search(r"/(\d+)$", cr)
        if m:
            total_bytes = int(m.group(1))
        elif cl and cl.isdigit() and resp.status == 200:
            total_bytes = int(cl)

        preview_lines: list[str] = []
        decode_note = "plain"
        try:
            if url.endswith(".gz") or raw[:2] == b"\x1f\x8b":
                decode_note = "gzip-partial"
                dec = gzip.GzipFile(fileobj=io.BytesIO(raw))
                chunks = []
                try:
                    chunks.append(dec.read(32768))
                except EOFError:
                    pass
                text = b"".join(chunks).decode("utf-8", errors="replace")
            else:
                text = raw[:16384].decode("utf-8", errors="replace")
            preview_lines = [ln[:240] for ln in text.splitlines()[:6]]
        except Exception as exc:
            decode_note = f"decode_err:{exc.__class__.__name__}"

        return {
            "ok": True,
            "vault_sealed": False,
            "status": resp.status,
            "final_url": resp.geturl(),
            "bytes_read": len(raw),
            "total_bytes": total_bytes,
            "size_mb": round(total_bytes / (1024 * 1024), 3) if total_bytes is not None else None,
            "elapsed_s": round(dt, 3),
            "mb_per_s": round((len(raw) / (1024 * 1024)) / dt, 3),
            "decode_note": decode_note,
            "preview_lines": preview_lines,
        }


def _list_html_dir(url: str) -> dict[str, Any]:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=TIMEOUT_SEC, context=_ctx()) as resp:
        html = resp.read().decode("utf-8", errors="replace")
    hrefs = sorted(set(re.findall(r'href="([^"?/][^"]*)"', html)))
    return {"ok": True, "url": resp.geturl(), "n_entries": len(hrefs), "entries": hrefs[:80]}


def probe_zenodo(rec_id: str, label: str, header_probe_keys: list[str] | None = None) -> dict[str, Any]:
    api_url = f"https://zenodo.org/api/records/{rec_id}"
    try:
        res = _get_json(api_url)
    except Exception as exc:
        return {"record_id": rec_id, "label": label, "ok": False, "error": str(exc)}
    meta = res["json"]
    files = []
    total_bytes = 0
    for f in meta.get("files", []):
        sz = int(f.get("size", 0))
        total_bytes += sz
        key = f.get("key", "")
        dl = f.get("links", {}).get("self", "")
        entry: dict[str, Any] = {
            "key": key,
            "size_bytes": sz,
            "size_mb": round(sz / (1024 * 1024), 3),
            "checksum": f.get("checksum", ""),
            "download_url": dl,
        }
        if header_probe_keys and key in header_probe_keys and dl:
            try:
                entry["probe"] = _head_or_range(dl, probe_bytes=131072, is_vault=False)
            except Exception as exc:
                entry["probe"] = {"ok": False, "error": str(exc)}
        files.append(entry)
    return {
        "record_id": rec_id,
        "label": label,
        "ok": True,
        "title": meta.get("metadata", {}).get("title"),
        "doi": meta.get("doi"),
        "license": meta.get("metadata", {}).get("license", {}).get("id"),
        "publication_date": meta.get("metadata", {}).get("publication_date"),
        "n_files": len(files),
        "total_bytes": total_bytes,
        "total_mb": round(total_bytes / (1024 * 1024), 3),
        "files": files,
    }


def probe_github_repo(owner_repo: str, label: str, subpaths: list[str] | None = None) -> dict[str, Any]:
    out: dict[str, Any] = {"repo": owner_repo, "label": label, "ok": False}
    try:
        info = _get_json(f"https://api.github.com/repos/{owner_repo}")["json"]
        out["ok"] = True
        out["default_branch"] = info.get("default_branch")
        out["description"] = info.get("description")
        out["size_kb"] = info.get("size")
        out["license"] = (info.get("license") or {}).get("spdx_id")
        root = _get_json(f"https://api.github.com/repos/{owner_repo}/contents")["json"]
        out["root_entries"] = [
            {"name": x.get("name"), "type": x.get("type"), "size": x.get("size")}
            for x in root
            if isinstance(x, dict)
        ]
        if subpaths:
            out["subpaths"] = {}
            for sp in subpaths:
                try:
                    sub = _get_json(f"https://api.github.com/repos/{owner_repo}/contents/{sp}")["json"]
                    if isinstance(sub, list):
                        out["subpaths"][sp] = [
                            {"name": x.get("name"), "type": x.get("type"), "size": x.get("size"), "download_url": x.get("download_url")}
                            for x in sub
                        ]
                    elif isinstance(sub, dict):
                        out["subpaths"][sp] = {"name": sub.get("name"), "size": sub.get("size"), "download_url": sub.get("download_url")}
                except Exception as exc:
                    out["subpaths"][sp] = {"error": str(exc)}
    except Exception as exc:
        out["error"] = str(exc)
    return out


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    report: dict[str, Any] = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "local_scratch_cap_gb": 15.0,
        "cryptic_mtb": {},
        "ngonorrhoeae": {},
        "spneumoniae_conditional": {},
    }

    # 1. CRyPTIC M. tuberculosis
    ebi_base = "https://ftp.ebi.ac.uk/pub/databases/cryptic/release_june2022/"
    for key, url in [
        ("ebi_root", ebi_base),
        ("ebi_reuse_dir", ebi_base + "reuse/"),
        ("ebi_gwas2022_dir", ebi_base + "pubs/gwas2022/"),
    ]:
        try:
            report["cryptic_mtb"][key] = _list_html_dir(url)
        except Exception as exc:
            report["cryptic_mtb"][key] = {"ok": False, "url": url, "error": str(exc)}

    try:
        report["cryptic_mtb"]["reuse_table_probe"] = _head_or_range(
            ebi_base + "reuse/CRyPTIC_reuse_table_20221019.csv", probe_bytes=131072, is_vault=False
        )
    except Exception as exc:
        report["cryptic_mtb"]["reuse_table_probe"] = {"ok": False, "error": str(exc)}

    report["cryptic_mtb"]["zenodo_15679731"] = probe_zenodo(
        "15679731",
        "CRyPTIC M. tb Zenodo archive",
        header_probe_keys=["GENOMES.csv.gz", "MUTATIONS.csv.gz", "VARIANTS.csv.gz", "DST_MEASUREMENTS.csv.gz", "EFFECTS.csv.gz"],
    )
    report["cryptic_mtb"]["zenodo_15679730"] = probe_zenodo("15679730", "CRyPTIC M. tb schema record")

    # 2. N. gonorrhoeae GISP + External
    report["ngonorrhoeae"]["zenodo_2618836"] = probe_zenodo(
        "2618836",
        "Schubert et al. 2019 / GISP N. gonorrhoeae",
    )
    report["ngonorrhoeae"]["github_rase_gisp"] = probe_github_repo(
        "c2-d2/rase-db-ngonorrhoeae-gisp",
        "GISP N. gonorrhoeae RASE DB (assemblies, tree, BAPS, MICs)",
        subpaths=["isolates", "metadata", "data"],
    )
    report["ngonorrhoeae"]["github_gradlab_mtrD"] = probe_github_repo(
        "gradlab/mtrD-resistance",
        "Ma et al. 2020 / Grad lab N. gonorrhoeae mtrD resistance",
        subpaths=["data", "metadata"],
    )
    report["ngonorrhoeae"]["github_gradlab_gc_gwas"] = probe_github_repo(
        "gradlab/gwas",
        "Grad lab N. gonorrhoeae GWAS (if exists)",
    )

    # 3. Conditional S. pneumoniae
    try:
        report["spneumoniae_conditional"]["figshare_14091179_vault_head"] = _head_or_range(
            "https://ndownloader.figshare.com/files/14091179", is_vault=True
        )
    except Exception as exc:
        report["spneumoniae_conditional"]["figshare_14091179_vault_head"] = {"ok": False, "error": str(exc)}

    report["spneumoniae_conditional"]["github_spn_pbp"] = probe_github_repo(
        "pathogenwatch-oss/spn-resistance-pbp",
        "Pathogenwatch S. pneumoniae PBP resistance",
        subpaths=["data"],
    )
    report["spneumoniae_conditional"]["github_gps"] = probe_github_repo(
        "GlobalPneumoSeq/GPS_metadata",
        "GPS metadata repo check",
    )

    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n")

    # Render concise human-readable markdown summary
    lines = [
        "# CP0 Live Dataset Verification Report — `WEFT-Epidemiology`",
        "",
        f"*Generated programmatically by `pilot/cp0_verify_datasets.py` at `{report['generated_utc']}`. `VAULT_FINAL` files were HEAD-probed only (zero content opened).*",
        "",
        "## 1. CRyPTIC *M. tuberculosis*",
    ]
    z_mtb = report["cryptic_mtb"]["zenodo_15679731"]
    lines.append(f"- **Zenodo `15679731`:** ok=`{z_mtb.get('ok')}`, title=`{z_mtb.get('title')}`, DOI=`{z_mtb.get('doi')}`, license=`{z_mtb.get('license')}`, total=`{z_mtb.get('total_mb')} MB` across `{z_mtb.get('n_files')}` files.")
    for f in z_mtb.get("files", []):
        pr = f.get("probe", {})
        hdr = pr.get("preview_lines", [""])[0] if pr.get("ok") else ""
        lines.append(f"  - `{f['key']}`: `{f['size_mb']} MB`, md5=`{f['checksum']}`" + (f", speed=`{pr.get('mb_per_s')} MB/s`, hdr=`{hdr[:120]}`" if hdr else ""))
    ebi_r = report["cryptic_mtb"]["reuse_table_probe"]
    lines.append(f"- **EMBL-EBI `CRyPTIC_reuse_table_20221019.csv`:** ok=`{ebi_r.get('ok')}`, size=`{ebi_r.get('size_mb')} MB`, speed=`{ebi_r.get('mb_per_s')} MB/s`.")
    if ebi_r.get("preview_lines"):
        lines.append(f"  - Header: `{ebi_r['preview_lines'][0][:160]}`")
    gwas_dir = report["cryptic_mtb"]["ebi_gwas2022_dir"]
    lines.append(f"- **EMBL-EBI `pubs/gwas2022/`:** ok=`{gwas_dir.get('ok')}`, entries=`{gwas_dir.get('entries', [])[:20]}`")

    lines.extend(["", "## 2. *Neisseria gonorrhoeae* (GISP + External)"])
    z_ng = report["ngonorrhoeae"]["zenodo_2618836"]
    lines.append(f"- **Zenodo `2618836`:** ok=`{z_ng.get('ok')}`, title=`{z_ng.get('title')}`, total=`{z_ng.get('total_mb')} MB` across `{z_ng.get('n_files')}` files.")
    for f in z_ng.get("files", [])[:15]:
        lines.append(f"  - `{f['key']}`: `{f['size_mb']} MB`, md5=`{f['checksum']}`")
    for k in ("github_rase_gisp", "github_gradlab_mtrD", "github_gradlab_gc_gwas"):
        g = report["ngonorrhoeae"][k]
        lines.append(f"- **GitHub `{g['repo']}`:** ok=`{g.get('ok')}`, size=`{g.get('size_kb')} KB`, license=`{g.get('license')}`, root=`{[x['name'] for x in g.get('root_entries', [])]}`")

    lines.extend(["", "## 3. Conditional *Streptococcus pneumoniae*"])
    fh = report["spneumoniae_conditional"]["figshare_14091179_vault_head"]
    lines.append(f"- **Figshare `14091179` (`VAULT_FINAL`, HEAD-only):** ok=`{fh.get('ok')}`, size=`{fh.get('size_mb')} MB`, vault_sealed=`{fh.get('vault_sealed')}`.")
    for k in ("github_spn_pbp", "github_gps"):
        g = report["spneumoniae_conditional"][k]
        lines.append(f"- **GitHub `{g['repo']}`:** ok=`{g.get('ok')}`, size=`{g.get('size_kb')} KB`, root=`{[x['name'] for x in g.get('root_entries', [])]}`")

    OUT_MD.write_text("\n".join(lines) + "\n")
    print(f"Wrote {OUT_JSON} and {OUT_MD}")


if __name__ == "__main__":
    main()
