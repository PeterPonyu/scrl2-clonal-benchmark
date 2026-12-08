#!/usr/bin/env python3
"""Generate LaTeX body for the concise scRL2 supplement directly from SUPPLEMENT.md."""

from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
BENCHMARK_DIR = HERE.parent
SUPP_MD = BENCHMARK_DIR / "SUPPLEMENT.md"
OUT_TEX = HERE / "generated" / "supp_body.tex"


def tex_escape(text: str, allow_math: bool = True, for_toc: bool = False) -> str:
    """Escape LaTeX special characters while converting common Unicode math/dashes."""
    parts = re.split(r"(`[^`]+`)", text)
    out = []
    for part in parts:
        if part.startswith("`") and part.endswith("`"):
            inner = part[1:-1]
            if not for_toc and " " not in inner and len(inner) >= 22 and re.search(r"[/_.\-]", inner):
                out.append(r"\nolinkurl{" + inner + "}")
                continue
            inner = (
                inner.replace("\\", r"\textbackslash{}")
                .replace("_", r"\_")
                .replace("%", r"\%")
                .replace("&", r"\&")
                .replace("#", r"\#")
                .replace("$", r"\$")
                .replace("{", r"\{")
                .replace("}", r"\}")
                .replace("~", r"\textasciitilde{}")
                .replace("^", r"\textasciicircum{}")
            )
            out.append(inner if for_toc else (r"\texttt{" + inner + "}"))
            continue

        def repl_link(m):
            label, url = m.group(1), m.group(2)
            if url.startswith(("http://", "https://")):
                return r"\href{" + url + "}{" + tex_escape(label, allow_math=allow_math) + "}"
            ref_name = Path(url).name
            return tex_escape(label, allow_math=allow_math) + r" (\texttt{" + ref_name.replace("_", r"\_") + "})"

        part = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", repl_link, part)
        bold_segs = re.split(r"(\*\*[^*]+\*\*)", part)
        seg_out = []
        for seg in bold_segs:
            is_bold = seg.startswith("**") and seg.endswith("**")
            s = seg[2:-2] if is_bold else seg
            subparts = re.split(r"(\\href\{[^}]*\}\{[^}]*\}|\\nolinkurl\{[^}]*\}|\\texttt\{[^}]*\})", s)
            sub_out = []
            for sp in subparts:
                if sp.startswith((r"\href{", r"\nolinkurl{", r"\texttt{")):
                    sub_out.append(sp)
                    continue
                sp = sp.replace("&#124;", "|")
                sp = sp.replace("->", "\x00ARROW\x00")
                sp = sp.replace("→", "\x00ARROW\x00")
                sp = sp.replace("\\", r"\textbackslash{}")
                sp = sp.replace("&", r"\&")
                sp = sp.replace("%", r"\%")
                sp = sp.replace("$", r"\$")
                sp = sp.replace("#", r"\#")
                sp = sp.replace("_", r"\_")
                sp = sp.replace("{", r"\{")
                sp = sp.replace("}", r"\}")
                sp = sp.replace("~", r"\textasciitilde{}")
                sp = sp.replace("^", r"\textasciicircum{}")
                sp = sp.replace("—", "---")
                sp = sp.replace("–", "--")
                sp = sp.replace("’", "'").replace("‘", "`")
                sp = sp.replace("“", "``").replace("”", "''")
                sp = sp.replace("·", r"$\cdot$")
                sp = sp.replace("×", r"$\times$")
                sp = sp.replace("≥", r"$\ge$")
                sp = sp.replace("ρ", r"$\rho$")
                sp = sp.replace("α", r"$\alpha$")
                sp = sp.replace("β", r"$\beta$")
                sp = sp.replace("∝", r"$\propto$")
                sp = sp.replace("∈", r"$\in$")
                sp = sp.replace("≤", r"$\le$")
                sp = sp.replace("−∞", r"$-\infty$")
                sp = sp.replace("+∞", r"$+\infty$")
                sp = sp.replace("∞", r"$\infty$")
                sp = sp.replace("−", r"$-$")
                sp = re.sub(r"10⁻([⁰¹²³⁴⁵⁶⁷⁸⁹]+)", lambda m: "$10^{-" + m.group(1).translate(str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")) + "}$", sp)
                sp = sp.replace("10⁻⁴", r"$10^{-4}$")
                sp = sp.replace("10⁻¹²", r"$10^{-12}$")
                sp = sp.replace("⁻", r"$^{-}$")
                if allow_math:
                    sp = re.sub(r"(?<![A-Za-z0-9\\])-(\d)", r"$-\1$", sp)
                sp = sp.replace("\x00ARROW\x00", r"$\to$")
                sub_out.append(sp)
            joined = "".join(sub_out)
            if is_bold:
                joined = r"\textbf{" + joined + "}"
            seg_out.append(joined)
        out.append("".join(seg_out))
    return "".join(out)


def fmt_cell(val: str) -> str:
    val = val.strip()
    if val in ("—", "---", "--"):
        return "---"
    s = tex_escape(val, allow_math=False)
    s = re.sub(r"(^|[\s\[])(-)(\d)", r"\1$-$\3", s)
    s = re.sub(r"(^|[\s\[])(\+)(\d)", r"\1$+$\3", s)
    return s


def parse_table(lines, idx):
    rows = []
    while idx < len(lines) and lines[idx].strip().startswith("|"):
        raw = lines[idx].strip()
        cells = [c.strip() for c in raw.strip("|").split("|")]
        rows.append(cells)
        idx += 1
    assert len(rows) >= 2
    headers = rows[0]
    aligns = rows[1]
    body = rows[2:]
    return headers, aligns, body, idx


def emit_table(headers, aligns, body, wide: bool = False, col_spec_override: str | None = None,
               floating: bool = True) -> list[str]:
    ncols = len(headers)
    spec = col_spec_override or "".join("r" if a.strip().endswith(":") else "l" for a in aligns)
    header_tex = " & ".join(r"\textbf{" + fmt_cell(h) + "}" for h in headers) + r" \\"
    use_tabx = "X" in spec
    env = "tabularx" if use_tabx else "tabular"
    width_arg = r"{\textwidth}" if use_tabx else ""
    font = r"\scriptsize" if wide else r"\footnotesize"
    sep = "2.5pt" if (wide or ncols >= 7) else "4pt"
    out = [
        r"\begin{table}[!htbp]" if floating else r"\par\smallskip{",
        r"\centering",
        font,
        rf"\setlength{{\tabcolsep}}{{{sep}}}",
        rf"\begin{{{env}}}{width_arg}{{{spec}}}",
        r"\toprule",
        header_tex,
        r"\midrule",
    ]
    for r in body:
        out.append(" & ".join(fmt_cell(c) for c in r) + r" \\")
    out.extend([r"\bottomrule", rf"\end{{{env}}}"])
    out.extend([r"\end{table}", r"\FloatBarrier", ""] if floating else [r"\par}", ""])
    return out


def main():
    lines = SUPP_MD.read_text().splitlines()
    out = []
    i = 0
    current_section = ""
    tbl_counter = 0
    keep_open = False          # a supplementary table's caption and grid sit in one minipage, never split by a page
    figure_captions = {}

    while i < len(lines):
        line = lines[i].rstrip()
        if line.startswith("# ") and not line.startswith("## "):
            i += 1
            continue

        if line.startswith("## "):
            title = line[3:].strip()
            current_section = title
            tbl_counter = 0
            if title == "Supplementary figures":
                out.append(r"\clearpage")
                out.append(r"\section*{Supplementary Figures}")
                out.append(r"\addcontentsline{toc}{section}{Supplementary Figures}")
                i += 1
                j = i
                while j < len(lines) and not lines[j].strip():
                    j += 1
                if j < len(lines) and lines[j].strip().startswith("|"):  # optional caption table
                    _, _, body, i = parse_table(lines, j)
                    for r in body:
                        figure_captions[r[0].strip()] = r[1].strip()
                continue
            assert not keep_open, f"{current_section}: no table before the next heading"
            out.append(r"\section*{" + tex_escape(title, allow_math=False) + "}")
            out.append(r"\addcontentsline{toc}{section}{" + tex_escape(title, allow_math=False, for_toc=True) + "}")
            if title.startswith("Supplementary Table"):
                out.append(r"\noindent\begin{minipage}{\linewidth}")
                keep_open = True
            i += 1
            continue

        if line.startswith("### "):
            sub = line[4:].strip()
            m = re.match(r"^Figure (S\d+)\.\s*(.*)$", sub)
            if m:
                fid = m.group(1)
                cap_full = figure_captions.get(fid, m.group(2))
                j = i + 1                       # the figure file comes from the image line under the heading
                while j < len(lines) and not lines[j].strip():
                    j += 1
                img = re.match(r"^!\[[^\]]*\]\(figures/([^)]+)\.png\)$", lines[j].strip()) if j < len(lines) else None
                assert img, f"Figure {fid}: no image line under its heading"
                fig_pdf = img.group(1) + ".pdf"
                out.append(r"\begin{figure}[!htbp]")
                out.append(r"\centering")
                out.append(r"\includegraphics[width=\textwidth,height=0.82\textheight,keepaspectratio]{" + fig_pdf + "}")
                out.append(r"\caption*{\textbf{Supplementary Figure " + fid + ".} " + tex_escape(cap_full, allow_math=False) + "}")
                out.append(r"\end{figure}")
                out.append(r"\FloatBarrier")
                i += 1
                while i < len(lines) and (not lines[i].strip() or lines[i].strip().startswith("![")):
                    i += 1
                continue
            out.append(r"\subsection*{" + tex_escape(sub, allow_math=False) + "}")
            out.append(r"\addcontentsline{toc}{subsection}{" + tex_escape(sub, allow_math=False) + "}")
            i += 1
            continue

        if line.strip().startswith("```"):
            i += 1
            code_lines = []
            while i < len(lines) and not lines[i].strip().startswith("```"):
                code_lines.append(lines[i])
                i += 1
            i += 1
            out.append(r"\begin{lstlisting}[basicstyle=\ttfamily\footnotesize,breaklines=true,frame=leftline,framerule=1.5pt,rulecolor=\color{rulecol},backgroundcolor=\color{notebox},xleftmargin=4pt,framesep=5pt]")
            out.extend(code_lines)
            out.append(r"\end{lstlisting}")
            continue

        if line.strip().startswith("|"):
            headers, aligns, body, i = parse_table(lines, i)
            tbl_counter += 1
            wide = False
            override = None
            # one grid per table; (wide, column spec) by the table's number
            specs = {
                "Supplementary Note 1.": (False, r"r>{\raggedright\arraybackslash}p{1.6cm}>{\raggedright\arraybackslash}X>{\raggedright\arraybackslash}p{5.4cm}"),
                "Supplementary Table S1.": (False, r">{\raggedright\arraybackslash}p{3.0cm}>{\raggedright\arraybackslash}p{3.4cm}>{\raggedright\arraybackslash}X"),
                "Supplementary Table S2.": (False, r">{\raggedright\arraybackslash}X" + "r" * 9),
                "Supplementary Table S3.": (False, r">{\raggedright\arraybackslash}p{3.1cm}>{\raggedright\arraybackslash}X>{\raggedright\arraybackslash}p{3.6cm}"),
            }
            for key, (w, spec) in specs.items():
                if current_section.startswith(key):
                    assert tbl_counter == 1, f"{key} holds more than one table"
                    wide, override = w, spec
                    break

            out.extend(emit_table(headers, aligns, body, wide=wide, col_spec_override=override, floating=not keep_open))
            if keep_open:
                out.append(r"\end{minipage}\par\medskip")
                keep_open = False
            continue

        if not line.strip():
            out.append("")
            i += 1
            continue

        if line.startswith("- "):
            out.append(r"\begin{itemize}\setlength{\itemsep}{1pt}\setlength{\parskip}{0pt}")
            while i < len(lines) and lines[i].startswith("- "):
                out.append(r"\item " + tex_escape(lines[i][2:].strip(), allow_math=False))
                i += 1
            out.append(r"\end{itemize}")
            continue

        para = [line]
        i += 1
        while i < len(lines) and lines[i].strip() and not lines[i].startswith(("#", "|", "```")):
            para.append(lines[i].rstrip())
            i += 1
        text = " ".join(para)
        out.append(tex_escape(text, allow_math=False))
        out.append("")

    OUT_TEX.parent.mkdir(parents=True, exist_ok=True)
    OUT_TEX.write_text("\n".join(out) + "\n")
    print(f"Wrote {OUT_TEX} ({len(out)} lines)")


if __name__ == "__main__":
    main()
