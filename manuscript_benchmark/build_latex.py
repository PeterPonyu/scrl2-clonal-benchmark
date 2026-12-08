#!/usr/bin/env python3
"""Canonical LaTeX build and packaging entrypoint for the scRL2 benchmark paper."""

from __future__ import annotations

import csv
import hashlib
import io
import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

import fitz  # PyMuPDF

MANUSCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = MANUSCRIPT_DIR.parent
FIG_SRC_DIR = MANUSCRIPT_DIR / "figures"
LATEX_DIR = MANUSCRIPT_DIR / "latex"
FIGURES_DIR = LATEX_DIR / "figures"
BUILD_DIR = MANUSCRIPT_DIR / "build"
OUTPUT_DIR = MANUSCRIPT_DIR / "output"
MATRIX_PYTHON = REPO_ROOT / "env" / "matrix" / "bin" / "python"

FROZEN_DECISION_SHA256 = "40230091a7c375e70d4c7223ced1517da52a629559b64892a4bff44ef91d153d"

FIGURE_STEMS = (
    "Fig1_schematic",
    "Fig2_accuracy_cap",
    "Fig3_scaling_calibration",
    "Fig4_embedding_stability",
    "Fig5_propensity_timing",
    "Fig6_scalability_cytokine",
    "FigS1_accuracy_sensitivities",
    "FigS2_settings_ranking_transfer",
    "FigS3_perturbation_embedding",
    "FigS4_commitment_cytokine_detail",
    "FigS5_growth_kernels_via",
)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def run_cmd(cmd: list[str], cwd: Path) -> subprocess.CompletedProcess[str]:
    # LaTeX prints T1-encoded text (for example the e-acute of a name) as single bytes: decode leniently
    proc = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True, errors="replace")
    if proc.returncode != 0:
        sys.stderr.write(proc.stdout)
        sys.stderr.write(proc.stderr)
        raise RuntimeError(f"Command failed ({proc.returncode}): {' '.join(cmd)}")
    return proc


def verify_frozen_inputs() -> None:
    decision_path = REPO_ROOT / "results/benchmark/confirm/decision.json"
    got = sha256_bytes(decision_path.read_bytes())
    assert got == FROZEN_DECISION_SHA256, f"Frozen decision hash mismatch: {got}"


def strip_page_groups(pdf: Path) -> None:
    """Drop the page-level /Group of a figure PDF (Inkscape writes one). pdftex.def gives every included PDF page its own
    transparency group, and pdfTeX also copies the page's, so the form XObject would carry /Group twice, which strict
    PDF parsers report as a duplicate key."""
    doc = fitz.open(pdf)
    changed = False
    for page in doc:
        if doc.xref_get_key(page.xref, "Group")[0] != "null":
            doc.xref_set_key(page.xref, "Group", "null")
            changed = True
    data = doc.tobytes(garbage=3, deflate=True) if changed else None
    doc.close()
    if data is not None:
        pdf.write_bytes(data)


def rebuild_and_sync_figures() -> None:
    py = str(MATRIX_PYTHON if MATRIX_PYTHON.exists() else Path(sys.executable))
    run_cmd([py, "-I", str(LATEX_DIR / "make_fig1_schematic.py")], cwd=LATEX_DIR)
    for fig1 in (FIGURES_DIR / "Fig1_schematic.pdf", FIG_SRC_DIR / "Fig1_schematic.pdf"):
        strip_page_groups(fig1)
    run_cmd([py, "-I", str(FIG_SRC_DIR / "make_figures.py")], cwd=FIG_SRC_DIR)
    run_cmd([py, "-I", str(FIG_SRC_DIR / "make_supp_figures.py")], cwd=FIG_SRC_DIR)   # Figs S2, S5, register, bundle

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    for stem in FIGURE_STEMS:
        for ext in (".pdf", ".svg"):
            src = FIG_SRC_DIR / f"{stem}{ext}"
            if not src.exists():
                raise FileNotFoundError(f"Missing figure asset: {src}")
            dst = FIGURES_DIR / f"{stem}{ext}"
            if not dst.exists() or dst.read_bytes() != src.read_bytes():
                shutil.copy2(src, dst)
    for html_name in ("Fig1_schematic.html", "scRL2-figures.html"):
        src = FIG_SRC_DIR / html_name
        dst = FIGURES_DIR / html_name
        if src.exists() and (not dst.exists() or dst.read_bytes() != src.read_bytes()):
            shutil.copy2(src, dst)


def verify_cross_references() -> None:
    tex = (LATEX_DIR / "main.tex").read_text()
    supp = (MANUSCRIPT_DIR / "SUPPLEMENT.md").read_text()

    defined_tables = set(re.findall(r"^## Supplementary Table (S\d+)\.", supp, flags=re.M))
    defined_figs = set(re.findall(r"^### Figure (S\d+)\.", supp, flags=re.M))
    defined_notes = set(re.findall(r"^## Supplementary Note (\d+)\.", supp, flags=re.M))

    cited_tables = set(re.findall(r"Supplementary Table~?(S\d+)", tex))
    cited_figs = set(re.findall(r"Supplementary Figs?~?(S\d+)", tex))
    # Handle range citations like "Supplementary Figs~S1--S3" and "Supplementary Tables~S1--S7"
    for a, b in re.findall(r"Supplementary Figs~S(\d+)--S(\d+)", tex):
        cited_figs.update(f"S{k}" for k in range(int(a), int(b) + 1))
    for a, b in re.findall(r"Supplementary Tables~S(\d+)--S(\d+)", tex):
        cited_tables.update(f"S{k}" for k in range(int(a), int(b) + 1))
    cited_notes = set(re.findall(r"Supplementary Note~(\d+)", tex))
    for a, b in re.findall(r"Supplementary Notes~(\d+)--(\d+)", tex):
        cited_notes.update(str(k) for k in range(int(a), int(b) + 1))

    first_cited = {}
    for m in re.finditer(r"Supplementary Table~(S\d+)", tex):
        first_cited.setdefault(m.group(1), m.start())
    order = sorted(first_cited, key=first_cited.get)
    assert order == sorted(order, key=lambda t: int(t[1:])), f"Supplementary tables not numbered by first citation: {order}"
    assert set(order) == defined_tables, f"Supplementary tables cited only in a range: {defined_tables - set(order)}"
    assert cited_tables <= defined_tables, f"Undefined supp tables in main.tex: {cited_tables - defined_tables}"
    assert defined_tables <= cited_tables, f"Uncited supp tables: {defined_tables - cited_tables}"
    assert cited_figs <= defined_figs, f"Undefined supp figs in main.tex: {cited_figs - defined_figs}"
    assert defined_figs <= cited_figs, f"Uncited supp figs: {defined_figs - cited_figs}"
    assert cited_notes <= defined_notes, f"Undefined supp notes: {cited_notes - defined_notes}"
    assert defined_notes <= cited_notes, f"Uncited supp notes: {defined_notes - cited_notes}"

    # Verify abstract <= 250 words
    m_abs = re.search(r"\\abstract\{%(.*?)%?\n\}", tex, flags=re.S)
    assert m_abs, "Could not locate \\abstract block"
    abs_clean = re.sub(r"\\[a-zA-Z]+\{([^}]*)\}", r"\1", m_abs.group(1))
    abs_clean = re.sub(r"[\\{}%()$]", " ", abs_clean)
    words = [w for w in abs_clean.split() if w.strip()]
    assert len(words) <= 250, f"Abstract exceeds 250 words: {len(words)}"
    print(f"Cross-reference audit OK (Notes {sorted(defined_notes)}, Figs {sorted(defined_figs)}, Tables {sorted(defined_tables)}); abstract ~{len(words)} words.")


def build_and_verify_companion_zip(zip_path: Path) -> None:
    py = str(MATRIX_PYTHON if MATRIX_PYTHON.exists() else Path(sys.executable))
    supp_proc = run_cmd([py, "-I", "manuscript_benchmark/build_supplement.py"], cwd=REPO_ROOT)
    supp_disk = (MANUSCRIPT_DIR / "SUPPLEMENT.md").read_text()
    assert supp_proc.stdout == supp_disk, "build_supplement.py output differs from SUPPLEMENT.md on disk"

    zip_path.parent.mkdir(parents=True, exist_ok=True)
    run_cmd([py, "-I", "manuscript_benchmark/build_supplement.py", "--companion", str(zip_path)], cwd=REPO_ROOT)
    sys.path.insert(0, str(MANUSCRIPT_DIR))
    import build_supplement as BS

    with zipfile.ZipFile(zip_path) as zf:
        bad = zf.testzip()
        assert bad is None, f"Corrupt member in {zip_path}: {bad}"
        names = zf.namelist()
        rows = list(csv.DictReader(io.StringIO(zf.read("CONTENTS.tsv").decode()), delimiter="\t"))
        assert len(names) == len(rows) + 1 == len(set(names))
        assert set(names) == {"CONTENTS.tsv", *(r["archive_path"] for r in rows)}
        for row in rows:
            ap = row["archive_path"]
            data = zf.read(ap)
            rel_posix = ap.split("/", 1)[1]
            src = REPO_ROOT / rel_posix
            raw = src.read_bytes()
            expected = BS.archive_bytes(src)
            assert data == expected, f"Byte mismatch for {ap}"
            if BS.archive_is_frozen(rel_posix):
                assert data == raw, f"Frozen archive member modified: {ap}"
            else:
                assert b"concurrent_job" not in data, f"Cross-paper string left in {ap}"
                assert not re.search(rb"/home/[A-Za-z0-9_.-]+", data), f"Local path left in {ap}"
            assert int(row["bytes"]) == len(data)
            assert row["sha256"] == sha256_bytes(data)
            assert row["source_sha256"] == ("" if data == raw else sha256_bytes(raw))
        frozen_tables = {p.name for p in (REPO_ROOT / "results/benchmark/confirm/tables").glob("*.tsv")}
        indexed_names = {Path(r["archive_path"]).name for r in rows}
        assert frozen_tables <= indexed_names, f"Missing frozen tables: {frozen_tables - indexed_names}"


def check_latex_log(log_path: Path, allow_cls_overfull: bool = False) -> None:
    text = log_path.read_text(errors="replace")
    for pat in (
        r"^! ",
        r"LaTeX Warning: Reference .* undefined",
        r"LaTeX Warning: There were undefined citations",
        r"Citation .* undefined",
    ):
        matches = re.findall(pat, text, flags=re.M)
        assert not matches, f"LaTeX log {log_path.name} matched {pat!r}: {matches[:5]}"
    overfulls = re.findall(r"^Overfull \\hbox.*$", text, flags=re.M)
    if allow_cls_overfull:
        overfulls = [o for o in overfulls if "while \\output is active" not in o]
    assert not overfulls, f"Unexpected Overfull hbox in {log_path.name}: {overfulls[:5]}"


def compile_latex() -> None:
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    run_cmd([sys.executable, str(LATEX_DIR / "gen_supplement_tex.py")], cwd=LATEX_DIR)
    for stem, allow_cls in (("main", True), ("supplement", False)):
        run_cmd(
            ["latexmk", "-pdf", "-interaction=nonstopmode", f"-outdir={BUILD_DIR}", f"{stem}.tex"],
            cwd=LATEX_DIR,
        )
        check_latex_log(BUILD_DIR / f"{stem}.log", allow_cls_overfull=allow_cls)


def embed_zip_and_package(zip_path: Path) -> list[str]:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    main_out = OUTPUT_DIR / "scRL2-manuscript.pdf"
    supp_out = OUTPUT_DIR / "scRL2-supplement.pdf"
    shutil.copy2(BUILD_DIR / "main.pdf", main_out)

    deliverables = ["scRL2-manuscript.pdf", "scRL2-supplement.pdf", "scRL2-source-tables.zip"]
    for stem in FIGURE_STEMS:
        svg_name = f"{stem}.svg"
        shutil.copy2(FIG_SRC_DIR / svg_name, OUTPUT_DIR / svg_name)
        deliverables.append(svg_name)
    for html_name in ("Fig1_schematic.html", "scRL2-figures.html"):
        shutil.copy2(FIG_SRC_DIR / html_name, OUTPUT_DIR / html_name)
        deliverables.append(html_name)

    zip_bytes = zip_path.read_bytes()
    doc = fitz.open(BUILD_DIR / "supplement.pdf")
    assert doc.page_count > 0
    assert doc.get_toc(), "Supplement PDF is missing outline bookmarks"
    doc.embfile_add(
        zip_path.name,
        zip_bytes,
        filename=zip_path.name,
        ufilename=zip_path.name,
        desc="Numerical source records, protocols, figure provenance and SHA-256 contents index",
    )
    doc.save(supp_out, garbage=3, deflate=True)
    doc.close()

    with fitz.open(main_out) as dm:
        assert dm.page_count > 0
        assert dm.get_toc(), "Main manuscript PDF is missing outline bookmarks"
        assert "pdfTeX" in (dm.metadata.get("producer") or "")
    with fitz.open(supp_out) as ds:
        assert ds.page_count > 0
        assert ds.get_toc(), "Saved supplement PDF lost outline bookmarks"
        assert ds.embfile_count() == 1
        assert ds.embfile_get(0) == zip_bytes, "Embedded ZIP payload mismatch"
        assert "pdfTeX" in (ds.metadata.get("producer") or "")
    return deliverables


def write_manifest(deliverables: list[str]) -> None:
    lines = [f"{sha256_bytes((OUTPUT_DIR / name).read_bytes())}  {name}" for name in deliverables]
    (OUTPUT_DIR / "MANIFEST.sha256").write_text("\n".join(lines) + "\n")


def main() -> None:
    verify_frozen_inputs()
    rebuild_and_sync_figures()
    verify_cross_references()
    zip_path = OUTPUT_DIR / "scRL2-source-tables.zip"
    build_and_verify_companion_zip(zip_path)
    compile_latex()
    deliverables = embed_zip_and_package(zip_path)
    write_manifest(deliverables)
    print("Built scRL2 LaTeX deliverables successfully:")
    print((OUTPUT_DIR / "MANIFEST.sha256").read_text().strip())


if __name__ == "__main__":
    main()
