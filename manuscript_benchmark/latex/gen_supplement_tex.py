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
                sp = sp.replace("≤", r"$\le$")
                sp = sp.replace("−∞", r"$-\infty$")
                sp = sp.replace("+∞", r"$+\infty$")
                sp = sp.replace("∞", r"$\infty$")
                sp = sp.replace("−", r"$-$")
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


def emit_table(headers, aligns, body, wide: bool = False, col_spec_override: str | None = None) -> list[str]:
    ncols = len(headers)
    spec = col_spec_override or "".join("r" if a.strip().endswith(":") else "l" for a in aligns)
    header_tex = " & ".join(r"\textbf{" + fmt_cell(h) + "}" for h in headers) + r" \\"
    use_tabx = "X" in spec
    env = "tabularx" if use_tabx else "tabular"
    width_arg = r"{\textwidth}" if use_tabx else ""
    font = r"\scriptsize" if wide else r"\footnotesize"
    sep = "2.5pt" if (wide or ncols >= 7) else "4pt"
    out = [
        r"\begin{table}[!htbp]",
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
    out.extend([r"\bottomrule", rf"\end{{{env}}}", r"\end{table}", r"\FloatBarrier", ""])
    return out


def main():
    lines = SUPP_MD.read_text().splitlines()
    out = []
    i = 0
    current_section = ""
    tbl_counter = 0
    figure_captions = {}
    figure_files = {
        "S1": "FigS1_accuracy_sensitivities.pdf",
        "S2": "FigS2_perturbation_heatmaps.pdf",
        "S3": "FigS3_commitment_cytokine_detail.pdf",
    }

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
                while i < len(lines) and not lines[i].strip().startswith("|"):
                    i += 1
                if i < len(lines) and lines[i].strip().startswith("|"):
                    _, _, body, i = parse_table(lines, i)
                    for r in body:
                        figure_captions[r[0].strip()] = r[1].strip()
                continue
            if title.startswith("Supplementary Table S1."):
                out.append(r"\clearpage")
            out.append(r"\section*{" + tex_escape(title, allow_math=False) + "}")
            out.append(r"\addcontentsline{toc}{section}{" + tex_escape(title, allow_math=False, for_toc=True) + "}")
            i += 1
            continue

        if line.startswith("### "):
            sub = line[4:].strip()
            m = re.match(r"^Figure (S\d+)\.\s*(.*)$", sub)
            if m:
                fid = m.group(1)
                cap_full = figure_captions.get(fid, m.group(2))
                fig_pdf = figure_files[fid]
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
            if current_section.startswith("Supplementary Table S1."):
                override = r">{\raggedright\arraybackslash}p{3.0cm}>{\raggedright\arraybackslash}p{3.4cm}>{\raggedright\arraybackslash}X"
            elif current_section.startswith("Supplementary Table S2."):
                wide = True
                if tbl_counter == 1:
                    override = r">{\raggedright\arraybackslash}p{2.9cm}>{\raggedleft\arraybackslash}X>{\raggedleft\arraybackslash}p{4.3cm}>{\raggedleft\arraybackslash}p{2.8cm}"
                else:
                    override = r">{\raggedright\arraybackslash}p{2.6cm}rr>{\raggedleft\arraybackslash}p{1.65cm}>{\raggedleft\arraybackslash}p{1.75cm}>{\raggedleft\arraybackslash}X>{\raggedleft\arraybackslash}p{1.85cm}"
            elif current_section.startswith("Supplementary Table S3."):
                override = r">{\raggedright\arraybackslash}Xrrr"
            elif current_section.startswith("Supplementary Table S4."):
                wide = True
                if tbl_counter == 1:
                    override = r">{\raggedright\arraybackslash}p{2.6cm}rr>{\raggedleft\arraybackslash}p{1.5cm}>{\raggedleft\arraybackslash}p{1.8cm}>{\raggedleft\arraybackslash}X>{\raggedleft\arraybackslash}p{1.7cm}"
                else:
                    override = r">{\raggedright\arraybackslash}p{3.0cm}rrr>{\raggedleft\arraybackslash}X"
            elif current_section.startswith("Supplementary Table S5."):
                wide = True
                if tbl_counter == 1:
                    override = r">{\raggedright\arraybackslash}p{1.75cm}>{\raggedleft\arraybackslash}p{1.65cm}>{\raggedleft\arraybackslash}p{3.50cm}>{\raggedleft\arraybackslash}X>{\raggedleft\arraybackslash}X>{\raggedleft\arraybackslash}p{1.05cm}"
                else:
                    override = r">{\raggedright\arraybackslash}p{2.9cm}rrrrrr"
            elif current_section.startswith("Supplementary Table S6."):
                wide = True
                if tbl_counter == 1:
                    override = r">{\raggedright\arraybackslash}p{2.1cm}rrr>{\raggedright\arraybackslash}p{3.6cm}>{\raggedright\arraybackslash}X"
                else:
                    override = r">{\raggedright\arraybackslash}Xrrrrr"
            elif current_section.startswith("Supplementary Table S7."):
                override = r">{\raggedright\arraybackslash}p{3.1cm}>{\raggedright\arraybackslash}X>{\raggedright\arraybackslash}p{3.6cm}"

            out.extend(emit_table(headers, aligns, body, wide=wide, col_spec_override=override))
            continue

        if not line.strip():
            out.append("")
            i += 1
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
