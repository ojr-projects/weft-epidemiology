#!/usr/bin/env python3
"""CP0 data fetcher for WEFT-Epidemiology (non-vault DEV/VAL_DEV metadata & tables).

Downloads verified public files into gitignored `data/`, verifies Zenodo MD5 checksums,
enforces first-line VAULT_FINAL exclusion guard, and writes `results/cp0_fetch_manifest.json`.

Usage:
  python3 pilot/cp0_fetch_data.py --stage meta    # fast (~80 MB): metadata, MICs, predictions, sample variants, GISP tables/trees
  python3 pilot/cp0_fetch_data.py --stage full    # adds CRyPTIC MUTATIONS.csv.gz (1.4 GB) & VARIANTS.csv.gz (2.9 GB) + EFFECTS.csv.gz (183 MB)
"""

from __future__ import annotations

import argparse
import hashlib
import json
import ssl
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
RESULTS_DIR = REPO_ROOT / "results"
VERIFY_JSON = RESULTS_DIR / "cp0_dataset_verification.json"
MANIFEST_JSON = RESULTS_DIR / "cp0_fetch_manifest.json"

USER_AGENT = "weft-epidemiology-cp0-fetch/1.0"
VAULT_FORBIDDEN_SUBSTRINGS = ("14091179", "pyseer_tutorial", "vault_final")

CRYPTIC_META_KEYS = [
    "GENOMES.csv.gz",
    "UKMYC_PHENOTYPES.csv.gz",
    "DST_MEASUREMENTS.csv.gz",
    "PREDICTIONS.csv.gz",
    "COUNTRIES_LOOKUP.csv.gz",
    "SITES.csv.gz",
    "DRUG_CODES.csv.gz",
    "UKMYC_PLATES.csv.gz",
    "PLATE_LAYOUT.csv.gz",
    "VARIANTS_SAMPLE.csv.gz",
    "MUTATIONS_SAMPLE.csv.gz",
    "DATA_SCHEMA.pdf",
]

CRYPTIC_FULL_KEYS = [
    "EFFECTS.csv.gz",
    "MUTATIONS.csv.gz",
    "VARIANTS.csv.gz",
]


def _ctx() -> ssl.SSLContext:
    return ssl.create_default_context()


def _md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _download(url: str, dest: Path, expected_md5: str | None = None) -> dict[str, Any]:
    # First-line vault exclusion guard
    low = (url + " " + str(dest)).lower()
    if any(pat in low for pat in VAULT_FORBIDDEN_SUBSTRINGS):
        raise RuntimeError(f"VAULT_FINAL guard blocked download: {url} -> {dest}")

    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        got_md5 = _md5_file(dest)
        if not expected_md5 or got_md5 == expected_md5.replace("md5:", ""):
            return {
                "path": str(dest.relative_to(REPO_ROOT)),
                "url": url,
                "status": "cached",
                "size_bytes": dest.stat().st_size,
                "md5": got_md5,
                "md5_ok": True,
            }

    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    t0 = time.monotonic()
    h = hashlib.md5()
    nbytes = 0
    with urllib.request.urlopen(req, timeout=120, context=_ctx()) as resp, tmp.open("wb") as out:
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            out.write(chunk)
            h.update(chunk)
            nbytes += len(chunk)
    dt = max(time.monotonic() - t0, 1e-6)
    got_md5 = h.hexdigest()
    md5_ok = (not expected_md5) or (got_md5 == expected_md5.replace("md5:", ""))
    if not md5_ok:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"MD5 mismatch for {dest.name}: got {got_md5}, expected {expected_md5}")
    tmp.replace(dest)
    return {
        "path": str(dest.relative_to(REPO_ROOT)),
        "url": url,
        "status": "downloaded",
        "size_bytes": nbytes,
        "md5": got_md5,
        "md5_ok": md5_ok,
        "elapsed_s": round(dt, 2),
        "mb_per_s": round((nbytes / (1024 * 1024)) / dt, 3),
    }


def _gh_list_files(owner_repo: str, path: str) -> list[dict[str, Any]]:
    url = f"https://api.github.com/repos/{owner_repo}/contents/{path}"
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=30, context=_ctx()) as resp:
        items = json.loads(resp.read().decode("utf-8"))
    return items if isinstance(items, list) else [items]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["meta", "full"], default="meta")
    args = ap.parse_args()

    ver = json.loads(VERIFY_JSON.read_text())
    z_mtb_files = {f["key"]: f for f in ver["cryptic_mtb"]["zenodo_15679731"]["files"]}
    z_ng_files = {f["key"]: f for f in ver["ngonorrhoeae"]["zenodo_2618836"]["files"]}

    records: list[dict[str, Any]] = []

    # 1. CRyPTIC files
    keys = list(CRYPTIC_META_KEYS) + (list(CRYPTIC_FULL_KEYS) if args.stage == "full" else [])
    for k in keys:
        finfo = z_mtb_files[k]
        print(f"[cryptic] {k} ({finfo['size_mb']} MB)...", flush=True)
        rec = _download(finfo["download_url"], DATA_DIR / "cryptic" / k, finfo["checksum"])
        records.append(rec)

    # 2. GISP Zenodo 2618836 tree (30 KB)
    tree_info = z_ng_files["gcgs.tree.nw"]
    print("[ngon] gcgs.tree.nw...", flush=True)
    records.append(_download(tree_info["download_url"], DATA_DIR / "ngon_gisp" / "gcgs.tree.nw", tree_info["checksum"]))

    # 3. GitHub c2-d2/rase-db-ngonorrhoeae-gisp metadata/resistance/tree/published
    for sub in ["resistance", "tree", "published", "isolates"]:
        try:
            for item in _gh_list_files("c2-d2/rase-db-ngonorrhoeae-gisp", sub):
                if item.get("type") == "file" and item.get("download_url") and int(item.get("size", 0)) < 25_000_000:
                    dest = DATA_DIR / "ngon_gisp" / "rase" / sub / item["name"]
                    print(f"[rase] {sub}/{item['name']} ({int(item['size'])/1024:.1f} KB)...", flush=True)
                    records.append(_download(item["download_url"], dest))
        except Exception as exc:
            records.append({"repo": "rase", "sub": sub, "error": str(exc)})

    # 4. GitHub gradlab/mtrD-resistance metadata & mtrD
    for sub in ["metadata", "mtrD", "distances"]:
        try:
            for item in _gh_list_files("gradlab/mtrD-resistance", sub):
                if item.get("type") == "file" and item.get("download_url") and int(item.get("size", 0)) < 25_000_000:
                    dest = DATA_DIR / "ngon_mtrd" / sub / item["name"]
                    print(f"[mtrD] {sub}/{item['name']} ({int(item['size'])/1024:.1f} KB)...", flush=True)
                    records.append(_download(item["download_url"], dest))
        except Exception as exc:
            records.append({"repo": "mtrD", "sub": sub, "error": str(exc)})

    manifest = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "stage": args.stage,
        "vault_files_downloaded": 0,
        "total_mb": round(sum(r.get("size_bytes", 0) for r in records) / (1024 * 1024), 3),
        "files": records,
    }
    MANIFEST_JSON.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Done: {len(records)} entries, {manifest['total_mb']} MB total -> {MANIFEST_JSON}")


if __name__ == "__main__":
    main()
