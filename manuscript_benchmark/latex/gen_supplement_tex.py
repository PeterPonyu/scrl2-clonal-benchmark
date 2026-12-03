#!/usr/bin/env python3
"""Generate LaTeX body for the scRL2 supplement directly from SUPPLEMENT.md."""

from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
BENCHMARK_DIR = HERE.parent
SUPP_MD = BENCHMARK_DIR / "SUPPLEMENT.md"
OUT_TEX = HERE / "generated" / "supp_body.tex"


def tex_escape(text: str, allow_math: bool = True) -> str:
    """Escape LaTeX special characters while converting common Unicode math/dashes."""
    parts = re.split(r'(`[^`]+`)', text)
    out = []
    for part in parts:
        if part.startswith("`") and part.endswith("`"):
            inner = part[1:-1]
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
            out.append(r"\texttt{" + inner + "}")
            continue

        def repl_link(m):
            label, url = m.group(1), m.group(2)
            if url.startswith(("http://", "https://")):
                return r"\href{" + url + "}{" + tex_escape(label, allow_math=allow_math) + "}"
            ref_name = Path(url).name
            return tex_escape(label, allow_math=allow_math) + r" (\texttt{" + ref_name.replace("_", r"\_") + "})"

        part = re.sub(r'\[([^\]]+)\]\(([^)]+)\)', repl_link, part)
        bold_segs = re.split(r'(\*\*[^*]+\*\*)', part)
        seg_out = []
        for seg in bold_segs:
            is_bold = seg.startswith("**") and seg.endswith("**")
            s = seg[2:-2] if is_bold else seg
            subparts = re.split(r'(\\href\{[^}]*\}\{[^}]*\}|\\texttt\{[^}]*\})', s)
            sub_out = []
            for sp in subparts:
                if sp.startswith((r"\href{", r"\texttt{")):
                    sub_out.append(sp)
                    continue
                sp = sp.replace("&#124;", "|")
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
                    sp = re.sub(r'(?<![A-Za-z0-9\\])-(\d)', r'$-\1$', sp)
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
    s = re.sub(r'(^|[\s\[])(-)(\d)', r'\1$-$\3', s)
    s = re.sub(r'(^|[\s\[])(\+)(\d)', r'\1$+$\3', s)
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


def emit_table(headers, aligns, body, use_longtable: bool = False, wide: bool = False,
               col_spec_override: str | None = None) -> list[str]:
    ncols = len(headers)
    if col_spec_override:
        spec = col_spec_override
    else:
        spec = "".join("r" if a.strip().endswith(":") else "l" for a in aligns)

    out = []
    header_tex = " & ".join(r"\textbf{" + fmt_cell(h) + "}" for h in headers) + r" \\"
    if use_longtable:
        font = r"\scriptsize" if wide else r"\footnotesize"
        out.append("{")
        out.append(font)
        out.append(r"\setlength{\tabcolsep}{4pt}")
        out.append(r"\begin{longtable}{" + spec + "}")
        out.append(r"\toprule")
        out.append(header_tex)
        out.append(r"\midrule")
        out.append(r"\endfirsthead")
        out.append(r"\toprule")
        out.append(header_tex)
        out.append(r"\midrule")
        out.append(r"\endhead")
        out.append(r"\midrule")
        out.append(r"\multicolumn{" + str(ncols) + r"}{r}{\emph{Continued on next page}} \\")
        out.append(r"\endfoot")
        out.append(r"\bottomrule")
        out.append(r"\endlastfoot")
        for r in body:
            out.append(" & ".join(fmt_cell(c) for c in r) + r" \\")
        out.append(r"\end{longtable}")
        out.append("}")
    else:
        use_tabx = "X" in spec
        env = "tabularx" if use_tabx else "tabular"
        width_arg = r"{\textwidth}" if use_tabx else ""
        font = r"\scriptsize" if wide else r"\footnotesize"
        out.append(r"\begin{table}[!htbp]")
        out.append(r"\centering")
        out.append(font)
        if ncols >= 8:
            out.append(r"\setlength{\tabcolsep}{2.5pt}")
        else:
            out.append(r"\setlength{\tabcolsep}{4pt}")
        out.append(rf"\begin{{{env}}}{width_arg}{{{spec}}}")
        out.append(r"\toprule")
        out.append(header_tex)
        out.append(r"\midrule")
        for r in body:
            out.append(" & ".join(fmt_cell(c) for c in r) + r" \\")
        out.append(r"\bottomrule")
        out.append(rf"\end{{{env}}}")
        out.append(r"\end{table}")
        out.append(r"\FloatBarrier")
    out.append("")
    return out


def main():
    lines = SUPP_MD.read_text().splitlines()
    out = []
    i = 0
    current_section = ""
    figure_captions = {}
    figure_files = {
        "S1": "F2b.pdf",
        "S2": "F-cytokine.pdf",
        "S3": "F3.pdf",
        "S4": "F5.pdf",
        "S5": "F6.pdf",
        "S6": "FS-sizes.pdf",
    }

    while i < len(lines):
        line = lines[i].rstrip()
        if line.startswith("# ") and not line.startswith("## "):
            i += 1
            continue

        if line.startswith("## "):
            title = line[3:].strip()
            current_section = title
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
            elif title.startswith("Supplementary Table S4.") or title.startswith("Supplementary Table S8.") or title == "Reproduction":
                out.append(r"\clearpage")
            out.append(r"\section*{" + tex_escape(title, allow_math=False) + "}")
            out.append(r"\addcontentsline{toc}{section}{" + tex_escape(title, allow_math=False) + "}")
            i += 1
            continue

        if line.startswith("### "):
            sub = line[4:].strip()
            m = re.match(r'^Figure (S\d+)\.\s*(.*)$', sub)
            if m:
                fid = m.group(1)
                cap_full = figure_captions.get(fid, m.group(2))
                fig_pdf = figure_files[fid]
                out.append(r"\begin{figure}[!htbp]")
                out.append(r"\centering")
                out.append(r"\includegraphics[width=\textwidth,height=0.80\textheight,keepaspectratio]{" + fig_pdf + "}")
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
            use_long = False
            wide = False
            override = None
            if current_section.startswith("Supplementary Table S1."):
                override = r">{\raggedright\arraybackslash}p{3.0cm}>{\raggedright\arraybackslash}p{3.4cm}>{\raggedright\arraybackslash}X"
            elif current_section.startswith("Supplementary Table S2."):
                override = r"lrrrrr"
            elif current_section.startswith("Supplementary Table S3."):
                override = r"lrrrrr"
            elif current_section.startswith("Supplementary Table S4."):
                override = r">{\raggedright\arraybackslash}Xrrr"
            elif current_section.startswith("Supplementary Table S5."):
                override = r"lrrr"
            elif current_section.startswith("Supplementary Table S6."):
                override = r"lrrr>{\raggedright\arraybackslash}X"
            elif current_section.startswith("Supplementary Table S7."):
                if len(headers) == 7:
                    override = r"lrr>{\raggedleft\arraybackslash}p{1.7cm}>{\raggedleft\arraybackslash}p{2.0cm}>{\raggedleft\arraybackslash}p{3.3cm}>{\raggedleft\arraybackslash}p{1.9cm}"
                else:
                    override = r"lrrrr"
            elif current_section.startswith("Supplementary Table S8."):
                if len(body) > 15:
                    use_long = True
                    override = r"lrlrrrr"
                else:
                    wide = True
                    override = r">{\raggedright\arraybackslash}p{1.0cm}>{\raggedleft\arraybackslash}p{1.3cm}>{\raggedleft\arraybackslash}p{1.4cm}>{\raggedleft\arraybackslash}p{2.1cm}>{\raggedleft\arraybackslash}p{2.1cm}>{\raggedleft\arraybackslash}X>{\raggedleft\arraybackslash}p{2.1cm}"
            elif current_section.startswith("Supplementary Table S9."):
                wide = True
                override = r">{\raggedright\arraybackslash}p{1.40cm}>{\raggedleft\arraybackslash}p{1.45cm}>{\raggedleft\arraybackslash}p{1.35cm}>{\raggedleft\arraybackslash}p{1.45cm}>{\raggedleft\arraybackslash}p{1.35cm}>{\raggedleft\arraybackslash}p{1.65cm}>{\raggedleft\arraybackslash}X>{\raggedleft\arraybackslash}X>{\raggedleft\arraybackslash}p{1.00cm}"
            elif current_section.startswith("Supplementary Table S10."):
                wide = True
                override = r">{\raggedright\arraybackslash}p{1.9cm}>{\raggedleft\arraybackslash}X>{\raggedleft\arraybackslash}p{1.3cm}>{\raggedleft\arraybackslash}X>{\raggedleft\arraybackslash}p{1.8cm}>{\raggedleft\arraybackslash}p{1.5cm}"
            elif current_section.startswith("Supplementary Table S11."):
                wide = True
                override = r">{\raggedright\arraybackslash}p{1.9cm}>{\raggedleft\arraybackslash}p{1.0cm}>{\raggedleft\arraybackslash}p{2.0cm}>{\raggedleft\arraybackslash}p{2.0cm}>{\raggedleft\arraybackslash}p{1.8cm}>{\raggedleft\arraybackslash}X>{\raggedleft\arraybackslash}p{1.8cm}"

            out.extend(emit_table(headers, aligns, body, use_longtable=use_long, wide=wide, col_spec_override=override))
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
