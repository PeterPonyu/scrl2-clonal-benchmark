#!/usr/bin/env python3
"""Stage and sync lean GitHub/Zenodo code releases and Figshare source-data deposits for scRL2.

Never publishes Zenodo or Figshare records; creates private drafts with reserved DOIs and private links.
Tokens are read from ~/.zenodo_token and ~/.figshare_token and are never printed.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
import zipfile
from pathlib import Path

import openpyxl
import requests

MANUSCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = MANUSCRIPT_DIR.parent
RELEASE_DIR = MANUSCRIPT_DIR / "release"
GH_DIR = RELEASE_DIR / "github_repo"
ZENODO_DIR = RELEASE_DIR / "zenodo"
FIGSHARE_DIR = RELEASE_DIR / "figshare"
ZENODO_STATE = RELEASE_DIR / "zenodo_draft_state.json"
FIGSHARE_STATE = RELEASE_DIR / "figshare_state.json"

GITHUB_REPO = "PeterPonyu/scrl2-clonal-benchmark"
GITHUB_URL = f"https://github.com/{GITHUB_REPO}"
ZENODO_API = "https://zenodo.org/api"
FIGSHARE_API = "https://api.figshare.com/v2"

MIT_LICENSE = """MIT License

Copyright (c) 2026 Zeyu Fu

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_saved_dois() -> dict[str, str]:
    info: dict[str, str] = {"github": GITHUB_URL, "zenodo_doi": "", "figshare_doi": "", "figshare_link": ""}
    if ZENODO_STATE.exists():
        zs = json.loads(ZENODO_STATE.read_text())
        info["zenodo_doi"] = zs.get("doi", "")
    if FIGSHARE_STATE.exists():
        fs = json.loads(FIGSHARE_STATE.read_text())
        info["figshare_doi"] = fs.get("reserved_doi") or fs.get("doi", "")
        info["figshare_link"] = fs.get("private_link", "")
    return info


def copy_clean_tree(src: Path, dst: Path, exclude_exts: tuple[str, ...] = (".pyc", ".pyo"), max_bytes: int = 600_000) -> None:
    for root, dirs, files in os.walk(src):
        dirs[:] = sorted(
            d for d in dirs
            if d not in ("__pycache__", ".pytest_cache", ".omc", ".omx", ".git", "generated", "build", "output", "release")
        )
        rel_root = Path(root).relative_to(src)
        for fn in sorted(files):
            if fn.endswith(exclude_exts) or fn.startswith(".DS_Store"):
                continue
            p = Path(root) / fn
            if p.stat().st_size > max_bytes:
                continue
            out = dst / rel_root / fn
            out.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(p, out)


def build_excel_from_supplement(xlsx_path: Path) -> None:
    wb = openpyxl.Workbook()
    wb.remove(wb.active)

    # Sheet 1: Overview
    ws0 = wb.create_sheet("README")
    ws0.append(["Item", "Description"])
    ws0.append(["Study", "Predicting sampled clonal output from single-cell snapshots of up to 12,000 cells with eleven fate-probability methods"])
    ws0.append(["Author", "Zeyu Fu (ORCID: 0009-0001-8329-0108), Army Medical University"])
    ws0.append(["Contents", "Tables S1-S7 from SUPPLEMENT.md, complete raw archived TSVs, and per-figure provenance sheets."])
    ws0.append(["Companion archive", "scRL2-source-tables.zip holds the full verified numerical source tables, protocols, and provenance TSVs with CONTENTS.tsv."])

    lines = (MANUSCRIPT_DIR / "SUPPLEMENT.md").read_text().splitlines()
    sec = "Intro"
    tbl_num = 0
    i = 0
    while i < len(lines):
        line = lines[i].rstrip()
        if line.startswith("## "):
            sec = line[3:].strip()
            tbl_num = 0
            i += 1
            continue
        if line.strip().startswith("|") and i + 1 < len(lines) and "---" in lines[i + 1]:
            tbl_num += 1
            m = re.match(r"Supplementary Table (S\d+)", sec)
            base = f"Table_{m.group(1)}" if m else ("Supp_Figs_Index" if "figures" in sec.lower() else f"Sec_{len(wb.sheetnames)}")
            sheet_name = f"{base}_{tbl_num}" if tbl_num > 1 else base
            ws = wb.create_sheet(sheet_name[:31])
            hdr = [c.strip() for c in line.strip().strip("|").split("|")]
            ws.append(hdr)
            i += 2
            while i < len(lines) and lines[i].strip().startswith("|"):
                row = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                ws.append(row)
                i += 1
            continue
        i += 1

    # Add Figure provenance TSVs if present
    prov_files = [
        ("T1_datasets", REPO_ROOT / "results/benchmark/confirm/tables/T1.tsv"),
        ("T2_min2", REPO_ROOT / "results/benchmark/confirm/tables/T2.tsv"),
        ("T2_min5", REPO_ROOT / "results/benchmark/confirm/tables/T2b.tsv"),
        ("T3_native_min2", REPO_ROOT / "results/benchmark/confirm/tables/T3.tsv"),
        ("T5_perturbations", REPO_ROOT / "results/benchmark/confirm/tables/T5.tsv"),
        ("T10_settings", REPO_ROOT / "results/benchmark/confirm/tables/T10.tsv"),
        ("T13_runtime", REPO_ROOT / "results/benchmark/confirm/tables/T13.tsv"),
        ("S_sizes_full", REPO_ROOT / "results/benchmark/beside/report/S-sizes.tsv"),
        ("Cytokine_media_full", REPO_ROOT / "results/benchmark/beside/round2/cytokine/table.tsv"),
        ("Fig2_prov", MANUSCRIPT_DIR / "figures/Fig2_accuracy_cap.provenance.tsv"),
        ("Fig3_prov", MANUSCRIPT_DIR / "figures/Fig3_scaling_calibration.provenance.tsv"),
        ("Fig4_prov", MANUSCRIPT_DIR / "figures/Fig4_embedding_stability.provenance.tsv"),
        ("Fig5_prov", MANUSCRIPT_DIR / "figures/Fig5_propensity_timing.provenance.tsv"),
        ("Fig6_prov", MANUSCRIPT_DIR / "figures/Fig6_scalability_cytokine.provenance.tsv"),
        ("FigS1_prov", MANUSCRIPT_DIR / "figures/FigS1_accuracy_sensitivities.provenance.tsv"),
        ("FigS2_prov", MANUSCRIPT_DIR / "figures/FigS2_perturbation_heatmaps.provenance.tsv"),
        ("FigS3_prov", MANUSCRIPT_DIR / "figures/FigS3_commitment_cytokine_detail.provenance.tsv"),
    ]
    for sname, p in prov_files:
        if p.exists():
            ws = wb.create_sheet(sname[:31])
            with p.open("r", encoding="utf-8", errors="replace") as fh:
                for row in csv.reader(fh, delimiter="\t"):
                    ws.append(row)

    xlsx_path.parent.mkdir(parents=True, exist_ok=True)
    wb.save(xlsx_path)


def stage() -> None:
    dois = load_saved_dois()
    if GH_DIR.exists():
        # preserve .git if already initialized
        git_backup = RELEASE_DIR / "_tmp_git_backup"
        if (GH_DIR / ".git").exists():
            if git_backup.exists():
                shutil.rmtree(git_backup)
            shutil.move(str(GH_DIR / ".git"), str(git_backup))
        shutil.rmtree(GH_DIR)
        GH_DIR.mkdir(parents=True, exist_ok=True)
        if git_backup.exists():
            shutil.move(str(git_backup), str(GH_DIR / ".git"))
    else:
        GH_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Copy lean benchmark code & tests
    copy_clean_tree(REPO_ROOT / "benchmark", GH_DIR / "benchmark")

    # 2. Copy protocol & key benchmark records
    notes_dst = GH_DIR / "notes" / "benchmark"
    notes_dst.mkdir(parents=True, exist_ok=True)
    for fn in (
        "PROTOCOL.md",
        "PROTOCOL.sha256",
        "DEVIATIONS.md",
        "TOOLS_NOT_ENTERED.tsv",
        "FATEMAP_GSE233766_ELIGIBILITY.md",
        "STORM_GSE200610_ELIGIBILITY.md",
        "claim3_check_record.json",
    ):
        p = REPO_ROOT / "notes" / "benchmark" / fn
        if p.exists():
            shutil.copy2(p, notes_dst / fn)

    # 3. Copy manuscript_benchmark scripts, markdown, verification, vector figures, and LaTeX source
    mb_dst = GH_DIR / "manuscript_benchmark"
    mb_dst.mkdir(parents=True, exist_ok=True)
    for fn in (
        "DRAFT_v1.md",
        "SUPPLEMENT.md",
        "build_supplement.py",
        "build_latex.py",
        "verify_numbers.py",
        "CURRENT.md",
        "release_tools.py",
    ):
        p = MANUSCRIPT_DIR / fn
        if p.exists():
            shutil.copy2(p, mb_dst / fn)

    rev_src = MANUSCRIPT_DIR / "reviews" / "round3_2026_12_02"
    rev_dst = mb_dst / "reviews" / "round3_2026_12_02"
    rev_dst.mkdir(parents=True, exist_ok=True)
    for fn in ("median_sensitivity.py", "calibration.py", "size_medians.py"):
        p = rev_src / fn
        if p.exists():
            shutil.copy2(p, rev_dst / fn)

    copy_clean_tree(
        MANUSCRIPT_DIR / "figures",
        mb_dst / "figures",
        exclude_exts=(".pyc", ".pyo", ".png", ".pdf"),
        max_bytes=1_300_000,
    )
    copy_clean_tree(
        MANUSCRIPT_DIR / "latex",
        mb_dst / "latex",
        exclude_exts=(".pyc", ".pyo", ".png", ".svg"),
        max_bytes=600_000,
    )

    src_zip = MANUSCRIPT_DIR / "output" / "scRL2-source-tables.zip"
    assert src_zip.exists(), f"Missing {src_zip}; run build_latex.py first"
    with zipfile.ZipFile(src_zip) as zf:
        n_src_files = sum(1 for n in zf.namelist() if n != "CONTENTS.tsv")

    z_doi = dois["zenodo_doi"] or "(reserved on deposit)"
    f_doi = dois["figshare_doi"] or "(reserved on deposit)"

    readme_text = f"""# scRL2 Clonal Fate-Probability Benchmark

Reproducible code, frozen protocols, independent verification scripts, vector figures, and LaTeX manuscript sources for:

> **Predicting sampled clonal output from single-cell snapshots of up to 12,000 cells with eleven fate-probability methods**  
> Zeyu Fu (ORCID: 0009-0001-8329-0108), Army Medical University

## Overview

Across five longitudinal lineage-traced cohorts capped at 12,000 cells, eight methods scored in every cohort show negative median Brier skill relative to the terminal-abundance baseline in four cohorts (and compatibility with abundance in cytokine); missing methods cannot reverse negative medians on larger snapshots (up to 65,075 cells) in three cohorts. Subsampling predictions change nearly threefold more on 2-D UMAP than on 50 principal components (`P = 1.2e-4`), none of six evaluable snapshot methods satisfies both simulation criteria for invariance to terminal thinning and sensitivity to progenitor propensity, and clone-held-out calibration improves forecasts within cohorts across most method-cohort pairs.

## Archives & DOIs

To keep this code repository compact and fast to clone, raw single-cell datasets (`*.h5ad`) and large precomputed result tables live outside Git:

- **GitHub (code, verification & LaTeX sources):** {GITHUB_URL}
- **Zenodo (versioned code & interactive figure archive):** https://doi.org/{z_doi}
- **Figshare (source data archive `scRL2-source-tables.zip` & workbook `Supplementary_Source_Data.xlsx`):** https://doi.org/{f_doi}
- **scRL software (v2.0.0):** https://github.com/PeterPonyu/scRL (Zenodo: https://doi.org/10.5281/zenodo.24485926)

## Repository structure

- `benchmark/` — Benchmark harness, method adapters, simulation generators, scoring rules, post-hoc evaluations, and unit tests.
- `notes/benchmark/` — Frozen confirmation protocol (`PROTOCOL.md`, `PROTOCOL.sha256`), deviation ledger (`DEVIATIONS.md`), and external dataset eligibility records.
- `manuscript_benchmark/` — Manuscript text (`DRAFT_v1.md`), LaTeX sources (`latex/`), concise supplement builder (`build_supplement.py`, Notes `1–2`, `Figs S1–S3`, `Tables S1–S7`), numerical verifier (`verify_numbers.py`), standalone vector SVGs and interactive HTML viewer (`figures/*.svg`, `figures/scRL2-figures.html`, `latex/figures/Fig1_schematic.html`), and canonical LaTeX builder (`build_latex.py`).
- `DATA_RECORD.md` — Public accessions (GEO, Figshare, scLTdb) for all 16 single-cell cohorts.

## Quick verification

```sh
python3 manuscript_benchmark/verify_numbers.py
python3 manuscript_benchmark/build_latex.py
```

## License

Code is released under the MIT License (`LICENSE`).
"""

    data_record = f"""# Public Data Record — scRL2 Clonal Benchmark

All sixteen real single-cell datasets analysed in the benchmark are publicly available from their original archives (raw expression files are not redistributed in the code repository):

| ID | Tier | Dataset | Public Source |
|---|---|---|---|
| C1 | 1 | Mouse blood, LARRY transplant | GEO GSM4185643 |
| C2 | 1 | Mouse blood, LARRY cytokine cultures | GEO GSM4185644 |
| C3 | 1 | Mouse blood, CellTag-multi LSK | scLTdb (doi:10.5281/zenodo.12176634) |
| C4 | 1 | Mouse fibroblast reprogramming, CellTag-multi iEP | scLTdb (doi:10.5281/zenodo.12176634) |
| C5 | 1 | Mouse ventral midbrain, CREST | scLTdb (doi:10.5281/zenodo.12176634) |
| C8 | 1 | Human cord blood, LARRY culture | GEO GSE276896; Figshare 27908142 |
| C7 | 1 (sorted) | Human lung-cancer Watermelon | scLTdb (doi:10.5281/zenodo.12176634) |
| B1 | 1b | Mouse blood, LT-HSC transplant | scLTdb (doi:10.5281/zenodo.12176634) |
| B2 | 1b | Mouse blood, DARLIN | scLTdb (doi:10.5281/zenodo.12176634) |
| B6 | 1b | Zebrafish brain, scGESTALT | scLTdb (doi:10.5281/zenodo.12176634) |
| B9 | 1b | Mouse forebrain, TREX | scLTdb (doi:10.5281/zenodo.12176634) |
| B11 | 1b | Human cerebral organoids, iTracer | scLTdb (doi:10.5281/zenodo.12176634) |
| T1 | 2 | Human CD34+ bone marrow | Figshare 35826944 |
| T2 | 2 | Mouse pancreatic endocrinogenesis | GEO GSE132188; Figshare 25060877 |
| T4 | 2 | Mouse lung regeneration | GEO GSE141259; Figshare 25038224 |
| T5 | 2 | Young and old mouse haematopoiesis | GEO GSE255019 |

All derived numerical source tables ({n_src_files} files plus `CONTENTS.tsv` in `scRL2-source-tables.zip`) and `Supplementary_Source_Data.xlsx` are deposited on Figshare (`doi:{f_doi}`).
"""

    (GH_DIR / "README.md").write_text(readme_text)
    (GH_DIR / "DATA_RECORD.md").write_text(data_record)
    (GH_DIR / "LICENSE").write_text(MIT_LICENSE)
    (GH_DIR / ".gitignore").write_text("__pycache__/\n*.pyc\nmanuscript_benchmark/build/\nmanuscript_benchmark/latex/generated/\nmanuscript_benchmark/output/\nmanuscript_benchmark/release/\n")

    # Sanity check: lean repo sizes (keep large data/tables on Figshare)
    all_gh_files = [p for p in GH_DIR.rglob("*") if p.is_file() and ".git" not in p.parts]
    total_bytes = sum(p.stat().st_size for p in all_gh_files)
    max_file = max(all_gh_files, key=lambda p: p.stat().st_size)
    assert total_bytes < 15_000_000, f"GitHub repo too large: {total_bytes} bytes"
    assert max_file.stat().st_size < 1_300_000, f"Single file too large for code repo: {max_file}"

    # 4. Stage Zenodo code deposit (lean code archive only)
    if ZENODO_DIR.exists():
        shutil.rmtree(ZENODO_DIR)
    ZENODO_DIR.mkdir(parents=True, exist_ok=True)
    code_zip = ZENODO_DIR / "scrl2_benchmark_code.zip"
    with zipfile.ZipFile(code_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for p in sorted(all_gh_files):
            rel = p.relative_to(GH_DIR).as_posix()
            zf.writestr(zipfile.ZipInfo(rel, (2026, 12, 3, 0, 0, 0)), p.read_bytes(), compress_type=zipfile.ZIP_DEFLATED)
    (ZENODO_DIR / "README.md").write_text(readme_text)
    (ZENODO_DIR / "DATA_RECORD.md").write_text(data_record)
    z_sums = [f"{sha256_file(ZENODO_DIR / fn)}  {fn}" for fn in ("scrl2_benchmark_code.zip", "README.md", "DATA_RECORD.md")]
    (ZENODO_DIR / "SHA256SUMS").write_text("\n".join(z_sums) + "\n")

    # 5. Stage Figshare source-data deposit (numerical tables + Excel workbook)
    if FIGSHARE_DIR.exists():
        shutil.rmtree(FIGSHARE_DIR)
    FIGSHARE_DIR.mkdir(parents=True, exist_ok=True)
    src_zip = MANUSCRIPT_DIR / "output" / "scRL2-source-tables.zip"
    assert src_zip.exists(), f"Missing {src_zip}; run build_latex.py first"
    shutil.copy2(src_zip, FIGSHARE_DIR / "scRL2-source-tables.zip")
    build_excel_from_supplement(FIGSHARE_DIR / "Supplementary_Source_Data.xlsx")
    fig_readme = f"""# Source Data and Result Tables — scRL2 Clonal Benchmark

Source data package for:
**Predicting sampled clonal output from single-cell snapshots of up to 12,000 cells with eleven fate-probability methods**  
Author: Zeyu Fu (ORCID: 0009-0001-8329-0108), Army Medical University

## Files

- `scRL2-source-tables.zip` — Complete {n_src_files}-file archive of frozen benchmark tables (`T1–T14`, `S-sizes`, cytokine media), review JSONs, protocols, and mark-level figure provenance TSVs with `CONTENTS.tsv` SHA-256 manifest.
- `Supplementary_Source_Data.xlsx` — Multi-sheet spreadsheet containing Supplementary Tables S1–S7, full raw benchmark TSVs, and per-figure provenance sheets for Figures 2–6 and S1–S3.
- `MANIFEST.tsv` — Byte sizes, MD5, and SHA-256 checksums for this deposit.

Code, verification scripts, standalone vector SVGs (`Fig*.svg`, `scRL2-figures.html`), and LaTeX manuscript sources are archived separately on GitHub ({GITHUB_URL}) and Zenodo (doi:{z_doi}).
"""
    (FIGSHARE_DIR / "README.md").write_text(fig_readme)
    m_rows = ["filename\tbytes\tmd5\tsha256"]
    for fn in ("scRL2-source-tables.zip", "Supplementary_Source_Data.xlsx", "README.md"):
        fp = FIGSHARE_DIR / fn
        m_rows.append(f"{fn}\t{fp.stat().st_size}\t{md5_file(fp)}\t{sha256_file(fp)}")
    (FIGSHARE_DIR / "MANIFEST.tsv").write_text("\n".join(m_rows) + "\n")

    print(
        f"Staged scRL2 release:\n"
        f"  github_repo: {len(all_gh_files)} files, {total_bytes/1e6:.2f} MB (max {max_file.name}: {max_file.stat().st_size/1e3:.1f} KB)\n"
        f"  zenodo zip : {code_zip.stat().st_size/1e6:.2f} MB\n"
        f"  figshare   : scRL2-source-tables.zip ({(FIGSHARE_DIR/'scRL2-source-tables.zip').stat().st_size/1e6:.2f} MB), "
        f"Supplementary_Source_Data.xlsx ({(FIGSHARE_DIR/'Supplementary_Source_Data.xlsx').stat().st_size/1e3:.1f} KB)"
    )


def _req(method: str, url: str, headers: dict[str, str] | None = None, **kw) -> requests.Response:
    kw.setdefault("timeout", 120)
    for attempt in range(5):
        try:
            r = requests.request(method, url, headers=headers, **kw)
            if r.status_code >= 500:
                raise IOError(f"HTTP {r.status_code}")
            if not r.ok:
                raise RuntimeError(f"{method} {url}: {r.status_code} {r.text[:300]}")
            return r
        except (requests.RequestException, IOError):
            if attempt == 4:
                raise
            time.sleep(3 * (attempt + 1))
    raise RuntimeError("unreachable")


def sync_zenodo_draft() -> str:
    tok = Path("~/.zenodo_token").expanduser().read_text().strip()
    headers = {"Authorization": f"Bearer {tok}", "User-Agent": "scRL-release/1.0 (mailto:fuzeyu09@gmail.com)"}
    state = json.loads(ZENODO_STATE.read_text()) if ZENODO_STATE.exists() else {}

    meta = {
        "metadata": {
            "upload_type": "software",
            "title": "Analysis code and benchmark harness for: Predicting sampled clonal output from single-cell snapshots of up to 12,000 cells with eleven fate-probability methods",
            "creators": [{"name": "Fu, Zeyu", "affiliation": "Army Medical University", "orcid": "0009-0001-8329-0108"}],
            "description": (
                "<p>Reproducible benchmark harness, method adapters, simulation runners, "
                "protocols, independent mathematical verification scripts, standalone vector figures "
                "(SVG and self-contained HTML), and LaTeX manuscript sources for the scRL2 "
                "eleven-method clonal fate-probability benchmark. Complete numerical result tables "
                "and multi-sheet source workbooks are archived separately on Figshare; raw "
                "single-cell datasets are public and listed in DATA_RECORD.md.</p>"
            ),
            "access_right": "open",
            "license": "mit",
            "version": "1.0.0",
            "keywords": [
                "single-cell RNA sequencing",
                "fate probability",
                "lineage tracing",
                "clonal output",
                "benchmark",
                "calibration",
            ],
            "related_identifiers": [
                {"identifier": GITHUB_URL, "relation": "isSupplementTo", "resource_type": "software"},
                {"identifier": "10.5281/zenodo.24485926", "relation": "references", "resource_type": "software"},
            ],
            "prereserve_doi": True,
        }
    }

    if "id" not in state:
        d = _req("POST", f"{ZENODO_API}/deposit/depositions", headers=headers, json=meta).json()
        state = {
            "id": d["id"],
            "bucket": d["links"]["bucket"],
            "html": d["links"]["html"],
            "doi": d["metadata"]["prereserve_doi"]["doi"],
            "published": False,
            "uploaded": {},
        }
        ZENODO_STATE.write_text(json.dumps(state, indent=2) + "\n")
        print(f"Created Zenodo draft {state['id']} (reserved DOI: {state['doi']})")
    else:
        # Update metadata on existing draft (never publish)
        cur = _req("GET", f"{ZENODO_API}/deposit/depositions/{state['id']}", headers=headers).json()
        assert not cur.get("submitted"), f"Zenodo record {state['id']} is already published!"
        if FIGSHARE_STATE.exists():
            fdoi = json.loads(FIGSHARE_STATE.read_text()).get("reserved_doi")
            if fdoi:
                meta["metadata"]["related_identifiers"].append(
                    {"identifier": fdoi, "relation": "isDocumentedBy", "resource_type": "dataset"}
                )
        _req("PUT", f"{ZENODO_API}/deposit/depositions/{state['id']}", headers=headers, json=meta)

    for fn in ("scrl2_benchmark_code.zip", "README.md", "DATA_RECORD.md", "SHA256SUMS"):
        p = ZENODO_DIR / fn
        m = md5_file(p)
        if state["uploaded"].get(fn) == m:
            continue
        payload = p.read_bytes()
        resp = _req("PUT", f"{state['bucket']}/{fn}", headers=headers, data=payload, timeout=600).json()
        got = resp.get("checksum", "").replace("md5:", "")
        assert got == m, f"Zenodo MD5 mismatch for {fn}: {got} vs {m}"
        state["uploaded"][fn] = m
        ZENODO_STATE.write_text(json.dumps(state, indent=2) + "\n")
        print(f"  Zenodo uploaded {fn} ({p.stat().st_size} bytes, md5 ok)")

    return state["doi"]


def sync_figshare_private() -> tuple[str, str]:
    tok = Path("~/.figshare_token").expanduser().read_text().strip()
    headers = {"Authorization": f"token {tok}"}
    state = json.loads(FIGSHARE_STATE.read_text()) if FIGSHARE_STATE.exists() else {}

    src_zip = MANUSCRIPT_DIR / "output" / "scRL2-source-tables.zip"
    with zipfile.ZipFile(src_zip) as zf:
        n_src_files = sum(1 for n in zf.namelist() if n != "CONTENTS.tsv")

    title = "Source data and numerical result tables for: Predicting sampled clonal output from single-cell snapshots of up to 12,000 cells with eleven fate-probability methods"
    desc = (
        f"<p>Verified numerical source data package ({n_src_files} files plus CONTENTS.tsv SHA-256 "
        "manifest in <code>scRL2-source-tables.zip</code>) and <code>Supplementary_Source_Data.xlsx</code> "
        "(Supplementary Tables S1–S7, full archived benchmark TSVs, and mark-level figure provenance) "
        "for the scRL2 eleven-method clonal fate-probability benchmark.</p>"
        f"<p>Analysis code, protocols, standalone vector figures, and LaTeX manuscript sources are hosted at "
        f'<a href="{GITHUB_URL}">{GITHUB_URL}</a>.</p>'
    )

    if "id" not in state:
        r = _req(
            "POST",
            f"{FIGSHARE_API}/account/articles",
            headers=headers,
            json={"title": title, "description": desc, "defined_type": "dataset"},
        ).json()
        aid = int(r["location"].rstrip("/").split("/")[-1])
        # Reserve permanent DOI without publishing
        doi_resp = _req("POST", f"{FIGSHARE_API}/account/articles/{aid}/reserve_doi", headers=headers, json={}).json()
        state = {
            "id": aid,
            "title": title,
            "reserved_doi": doi_resp["doi"],
            "published": False,
            "files": {},
        }
        FIGSHARE_STATE.write_text(json.dumps(state, indent=2) + "\n")
        print(f"Created Figshare private item {aid} (reserved DOI: {state['reserved_doi']})")
    else:
        art_chk = _req("GET", f"{FIGSHARE_API}/account/articles/{state['id']}", headers=headers).json()
        assert not art_chk.get("is_public") and art_chk.get("status") != "public", "Figshare item is already public!"
        _req(
            "PUT",
            f"{FIGSHARE_API}/account/articles/{state['id']}",
            headers=headers,
            json={"title": title, "description": desc},
        )
        state["title"] = title
        FIGSHARE_STATE.write_text(json.dumps(state, indent=2) + "\n")

    art = _req("GET", f"{FIGSHARE_API}/account/articles/{state['id']}", headers=headers).json()
    assert not art.get("is_public") and art.get("status") != "public", "Figshare item is already public!"
    remote = {f["name"]: f for f in art.get("files", [])}

    for fn in ("scRL2-source-tables.zip", "Supplementary_Source_Data.xlsx", "README.md", "MANIFEST.tsv"):
        p = FIGSHARE_DIR / fn
        m = md5_file(p)
        sz = p.stat().st_size
        if fn in remote and remote[fn].get("computed_md5") == m:
            continue
        if fn in remote:
            _req("DELETE", f"{FIGSHARE_API}/account/articles/{state['id']}/files/{remote[fn]['id']}", headers=headers)
        loc = _req(
            "POST",
            f"{FIGSHARE_API}/account/articles/{state['id']}/files",
            headers=headers,
            json={"name": fn, "md5": m, "size": sz},
        ).json()["location"]
        info = _req("GET", loc, headers=headers).json()
        parts = _req("GET", info["upload_url"]).json()["parts"]
        with p.open("rb") as fh:
            for part in parts:
                fh.seek(part["startOffset"])
                chunk = fh.read(part["endOffset"] - part["startOffset"] + 1)
                _req("PUT", f"{info['upload_url']}/{part['partNo']}", data=chunk, timeout=600)
        _req("POST", f"{FIGSHARE_API}/account/articles/{state['id']}/files/{info['id']}", headers=headers)
        got = {}
        for _ in range(30):
            got = _req("GET", f"{FIGSHARE_API}/account/articles/{state['id']}/files/{info['id']}", headers=headers).json()
            if got.get("status") == "available":
                break
            time.sleep(2)
        assert got.get("computed_md5") == m, f"Figshare MD5 mismatch for {fn}"
        state["files"][fn] = {"id": info["id"], "size": sz, "md5": m, "md5_ok": True}
        FIGSHARE_STATE.write_text(json.dumps(state, indent=2) + "\n")
        print(f"  Figshare uploaded {fn} ({sz} bytes, md5 ok)")

    # Ensure active private reviewer link
    links = [l for l in _req("GET", f"{FIGSHARE_API}/account/articles/{state['id']}/private_links", headers=headers).json() if l.get("is_active")]
    if not links:
        requests.post(f"{FIGSHARE_API}/account/articles/{state['id']}/private_links", headers=headers, json={}, timeout=60)
        links = [l for l in _req("GET", f"{FIGSHARE_API}/account/articles/{state['id']}/private_links", headers=headers).json() if l.get("is_active")]
    if links:
        state["private_link"] = links[0]["html_location"]
        state["private_link_expires"] = links[0].get("expires_date")
        FIGSHARE_STATE.write_text(json.dumps(state, indent=2) + "\n")

    return state["reserved_doi"], state.get("private_link", "")


def push_github(commit_msg: str) -> None:
    repo_desc = "Reproducible code, protocols, vector figures, verification scripts, and LaTeX sources for the scRL2 clonal fate-probability benchmark"
    # Ensure remote repo exists (public) and description stays synced
    chk = subprocess.run(["gh", "repo", "view", GITHUB_REPO], text=True, capture_output=True)
    if chk.returncode != 0:
        subprocess.run(
            ["gh", "repo", "create", GITHUB_REPO, "--public", "--description", repo_desc],
            check=True,
        )
        print(f"Created public GitHub repo {GITHUB_URL}")
    else:
        subprocess.run(["gh", "repo", "edit", GITHUB_REPO, "--description", repo_desc], check=True)

    if not (GH_DIR / ".git").exists():
        subprocess.run(["git", "init", "-b", "main"], cwd=GH_DIR, check=True)
        subprocess.run(["git", "remote", "add", "origin", f"{GITHUB_URL}.git"], cwd=GH_DIR, check=True)

    subprocess.run(["git", "add", "-A"], cwd=GH_DIR, check=True)
    diff = subprocess.run(["git", "diff", "--cached", "--quiet"], cwd=GH_DIR)
    if diff.returncode != 0:
        subprocess.run(["git", "commit", "-m", commit_msg], cwd=GH_DIR, check=True)
    subprocess.run(["git", "push", "-u", "origin", "main"], cwd=GH_DIR, check=True)
    rev = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=GH_DIR, text=True, capture_output=True, check=True).stdout.strip()
    print(f"Pushed {GITHUB_URL} @ {rev}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cmd", choices=("stage", "draft-deposit", "push-github", "all"))
    ap.add_argument("--message", default="Update lean scRL2 benchmark code, vector figures, verification scripts, and manuscript sources")
    args = ap.parse_args()

    if args.cmd in ("stage", "all"):
        stage()
    if args.cmd in ("draft-deposit", "all"):
        fdoi, flink = sync_figshare_private()
        zdoi = sync_zenodo_draft()
        print(f"scRL2 DOIs -> Zenodo draft: {zdoi} | Figshare private: {fdoi} ({flink})")
    if args.cmd in ("push-github", "all"):
        push_github(args.message)


if __name__ == "__main__":
    main()
