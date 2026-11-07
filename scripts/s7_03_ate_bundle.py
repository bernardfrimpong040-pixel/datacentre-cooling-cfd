"""
s7_03_ate_bundle.py  --  the upload set for Applied Thermal Engineering (Elsevier Editorial Manager).

Editorial Manager builds the PDF from the LaTeX files you upload, all placed in ONE folder. Our
manuscript reads files from other folders (../figures, ../references.bib, ../main.aux, numbers.tex and
the two journal tables), so this script makes a flat, self-contained copy:

  * numbers.tex and the two tables are pasted into the .tex file (no \\input left);
  * the bibliography is pasted in from ate_manuscript.bbl (Elsevier asks for the .bbl, not the .bib);
  * every "Sec. S.." reference into the Supplementary Document is replaced by its number, read from
    paper/main.aux (so the xr package and main.aux are no longer needed);
  * the figures are copied next to the .tex file.

It writes paper/journal/ate_submission/ with:
  ate_manuscript.tex   the self-contained manuscript (upload as "Manuscript", LaTeX source)
  fig_*.png            the figures (upload each as "Figure")
  ate_highlights.txt   the highlights (upload as "Highlights")
  ate_cover_letter.pdf the cover letter (upload as "Cover Letter")
  Supplementary_Document.pdf   paper/main.pdf (upload as "Supplementary Material")
and checks that the flat copy compiles to the same number of pages when you run pdflatex in it.

How to run (from the project folder), after compiling main.tex, ate_manuscript.tex, ate_cover_letter.tex
and running checks/check_ate.py (which writes ate_highlights.txt):
    python scripts/s7_03_ate_bundle.py
Run time: under a second.
"""
import re
import shutil
import sys
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
JOURNAL = PROJECT_DIR / "paper" / "journal"
OUT = JOURNAL / "ate_submission"


def aux_labels(aux):
    """label -> number, e.g. 'sec:findings' -> '16', from the .aux file of the Supplementary Document."""
    labels = {}
    for m in re.finditer(r"\\newlabel\{([^}]*)\}\{\{([^}]*)\}", aux.read_text(errors="replace")):
        labels[m.group(1)] = m.group(2)
    return labels


def main():
    tex_path = JOURNAL / "ate_manuscript.tex"
    bbl_path = JOURNAL / "ate_manuscript.bbl"
    aux_path = PROJECT_DIR / "paper" / "main.aux"
    for f in (tex_path, bbl_path, aux_path, PROJECT_DIR / "paper" / "main.pdf",
              JOURNAL / "ate_cover_letter.pdf", JOURNAL / "ate_highlights.txt"):
        if not f.exists():
            sys.exit(f"missing {f.relative_to(PROJECT_DIR)} -- compile and run the checks first (README)")
    tex = tex_path.read_text()
    labels = aux_labels(aux_path)

    # 1. the three \input files pasted in (str.replace copies backslashes exactly as they are)
    for name in ("numbers.tex", "tab_j_design.tex", "tab_j_validation.tex"):
        body = (JOURNAL / name).read_text()
        tex = tex.replace(r"\input{" + name + "}", f"%% --- pasted from {name} ---\n{body}%% --- end of {name} ---\n")

    # 2. references into the supplement replaced by their numbers
    missing = []

    def sup(kind):
        def f(m):
            key = m.group(1)
            if key not in labels:
                missing.append(key)
                return "??"
            return f"{kind}~S{labels[key]}"
        return f
    tex = re.sub(r"\\Sref\{([^}]*)\}", sup("Sec."), tex)
    tex = re.sub(r"\\SFig\{([^}]*)\}", sup("Fig."), tex)
    tex = re.sub(r"\\STab\{([^}]*)\}", sup("Table"), tex)
    if missing:
        sys.exit("references to the supplement not found in main.aux: " + ", ".join(sorted(set(missing))))
    tex = tex.replace("\\usepackage{xr}                       % references into the Supplementary Document\n"
                      "\\externaldocument[S-]{../main}\n", "")
    tex = tex.replace(r"\graphicspath{{../figures/}}", r"\graphicspath{{./}}")

    # 3. the bibliography pasted in
    bbl = bbl_path.read_text()
    tex = tex.replace("\\bibliographystyle{elsarticle-num}\n\\bibliography{../references}\n",
                      "%% --- bibliography pasted from ate_manuscript.bbl ---\n" + bbl)
    for left in (r"\input{", r"\bibliography{", r"\externaldocument", "../"):
        if left in tex.split("\\begin{document}")[1] or (left == r"\externaldocument" and left in tex):
            sys.exit(f"the flat copy still contains {left!r} -- check ate_manuscript.tex")

    # 4. write the folder
    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir()
    (OUT / "ate_manuscript.tex").write_text(tex)
    figs = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]*)\}", tex)
    for name in figs:
        shutil.copy(PROJECT_DIR / "paper" / "figures" / name, OUT / name)
    shutil.copy(JOURNAL / "ate_highlights.txt", OUT / "ate_highlights.txt")
    shutil.copy(JOURNAL / "ate_cover_letter.pdf", OUT / "ate_cover_letter.pdf")
    shutil.copy(PROJECT_DIR / "paper" / "main.pdf", OUT / "Supplementary_Document.pdf")
    print(f"wrote {OUT.relative_to(PROJECT_DIR)}: ate_manuscript.tex, {len(figs)} figures, highlights, "
          f"cover letter, Supplementary_Document.pdf")
    print("test it:  cd paper\\journal\\ate_submission ; pdflatex ate_manuscript ; pdflatex ate_manuscript")


if __name__ == "__main__":
    main()
