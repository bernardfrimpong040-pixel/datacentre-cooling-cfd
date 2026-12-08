"""
check_stage7.py  --  Automatic checks for Stage 7 (the journal manuscript for
the ASME Journal of Electronic Packaging, the supplement and the cover letter).

Compile the three documents first (the README lists the commands), because C4
reads their .log files. Then:

Normal use (all checks must PASS):
    python checks/check_stage7.py
    python checks/check_stage7.py --results other_folder   (numbers made from another results folder)
Proof that every check can catch a mistake (each must FAIL):
    python checks/check_stage7.py --demo-broken

The checks:
  C1  numbers up to date: paper/journal/numbers.tex and the two journal tables
      are exactly what scripts/s7_01_journal_numbers.py makes from the results
      now (so the manuscript shows the results of THIS computer's runs)
  C2  no result typed by hand: every number command used in the manuscript and
      the cover letter is defined in numbers.tex, the manuscript contains
      no decimal number followed by K or degrees C other than the few model
      inputs listed in ALLOWED_TYPED, and every wording that depends on the
      numbers (the list in s7_01, e.g. "exceeds 27 C at phi <= 0.9") still holds
  C3  length (ASME rules): abstract at most 250 words; the whole paper at most
      12,000 words, counting the text plus ASME's estimate for figures and
      tables (250 words for a single-column one, 500 for a double-column one)
  C4  compiled cleanly: manuscript, supplement and cover letter have a .log
      without undefined references or citations and without overfull lines;
      every reference into the supplement (S-...) was found
  C5  references: every key cited in the manuscript is in the bib file with a
      "% VERIFIED via" line, and has a DOI (ASME requires one) unless it is in
      NO_DOI with the reason none exists
  C6  figures: every figure file exists and is sharp enough to print at 300
      dots per inch at its width in the journal (single column 3.5 in, double
      column 7.1 in)
  C7  ASME parts and order: line numbers on, title, keywords, abstract, then
      Acknowledgment, Funding Data, Conflict of Interest, Data Availability
      Statement, nomenclature, references, in that order
  C8  cover letter names the journal and the manuscript's exact title; the
      Stage 6 checks C1 and C8 still pass

Run time: under a minute.
"""

import importlib.util
import json
import os
import re
import shutil
import struct
import sys
import tempfile
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "checks"))
import check_stage1 as s1          # noqa: E402

JOURNAL = PROJECT_DIR / "paper" / "journal"
# Version 2 (results reported without saying which computer ran them) is the one to submit; the
# checks use it when it exists, otherwise version 1.
MANUSCRIPT = JOURNAL / ("jep_manuscript_v2.tex" if (JOURNAL / "jep_manuscript_v2.tex").exists() else "jep_manuscript.tex")
LETTER = JOURNAL / ("cover_letter_v2.tex" if (JOURNAL / "cover_letter_v2.tex").exists() else "cover_letter.tex")
SUPPLEMENT = PROJECT_DIR / "paper" / "main.tex"
BIB = PROJECT_DIR / "paper" / "references.bib"
FIGURES = PROJECT_DIR / "paper" / "figures"
BROKEN = PROJECT_DIR / "checks" / "broken_inputs" / "stage7"
DEV = os.environ.get("DC_DEV_MACHINE") == "1"

# Model INPUTS (not results) that may be typed in the manuscript with a decimal point and a unit.
ALLOWED_TYPED = {"0.02~K",     # "halving the time step changes the averages by less than 0.02 K" (Stage 4 test)
                 "0.7~K"}      # a PUBLISHED value (mean error of Liu et al. 2023), not one of our results
# Works cited without a DOI, and why none can be given (ASME asks for a DOI wherever one exists).
NO_DOI = {
    "herrlin2005": "ASHRAE Transactions paper; ASHRAE Transactions papers have no DOIs",
    "herrlin2008": "ASHRAE Transactions paper; no DOI",
    "vangilder2007": "ASHRAE Transactions paper; no DOI",
    "ashrae2021thermal": "ASHRAE guideline (book); no DOI",
    "tozer2009": "ASHRAE Transactions paper; no DOI",
    "asmevv20": "ASME standard (V&V 20-2009); standards have no DOI",
}


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------- C1
def check_numbers_current(results_dir, journal_dir):
    """Make the numbers again from the results, in a temporary folder, and compare file by file."""
    gen = load_module("s7_01", PROJECT_DIR / "scripts" / "s7_01_journal_numbers.py")
    with tempfile.TemporaryDirectory() as tmp:
        R = gen.load_all(Path(results_dir))
        N = gen.number_list(R, Path(results_dir))
        fresh = {n: gen.fmt(v, d) for n, v, d, _ in N}
        old = {}
        path = Path(journal_dir) / "numbers.tex"
        if not path.exists():
            return False, "paper/journal/numbers.tex missing -- run python scripts/s7_01_journal_numbers.py"
        for m in re.finditer(r"\\newcommand\{\\(\w+)\}\{([^}]*)\}", path.read_text(encoding="utf-8")):
            old[m.group(1)] = m.group(2)
        diff = [n for n in fresh if old.get(n) != fresh[n]]
        if diff:
            n = diff[0]
            return False, (f"{len(diff)} number(s) out of date, e.g. \\{n} is {old.get(n)} in numbers.tex but "
                           f"{fresh[n]} from the results -- run python scripts/s7_01_journal_numbers.py")
        for name, func in (("tab_j_design.tex", gen.design_table), ("tab_j_validation.tex", gen.validation_table),
                           ("tab_j_kuzay.tex", gen.kuzay_table)):
            f = Path(journal_dir) / name
            if not f.exists() or f.read_text(encoding="utf-8") != func(R):
                return False, f"{name} is out of date -- run python scripts/s7_01_journal_numbers.py"
        Path(tmp).touch()
    return True, f"all {len(fresh)} numbers and the three journal tables match the results"


# ---------------------------------------------------------------- C2
def check_no_typed_results(manuscript, letter, journal_dir, conditions=None):
    defined = set(re.findall(r"\\newcommand\{\\(\w+)\}", (Path(journal_dir) / "numbers.tex").read_text(encoding="utf-8")))
    problems = []
    for doc in (manuscript, letter):
        text = Path(doc).read_text(encoding="utf-8")
        used = set(re.findall(r"\\(n[A-Z][A-Za-z]*)", text))
        missing = sorted(used - defined)
        if missing:
            problems.append(f"{Path(doc).name} uses undefined number(s): " + ", ".join(missing[:4]))
    body = Path(manuscript).read_text(encoding="utf-8")
    body = "\n".join(line.split("%")[0] for line in body.splitlines())           # drop comments
    typed = re.findall(r"\d+\.\d+~(?:K\b|\$\^\\circ\$C|\^\\circ\$C)", body)
    typed = [x for x in typed if x not in ALLOWED_TYPED]
    if typed:
        problems.append("result(s) typed by hand: " + ", ".join(typed[:4]))
    # wordings that depend on the numbers (written by s7_01 into results/stage7/journal_numbers.json)
    js = PROJECT_DIR / "results" / "stage7" / "journal_numbers.json"
    if conditions is None and js.exists():
        conditions = json.loads(js.read_text(encoding="utf-8")).get("wording_conditions", {})
    bad = [text for text, ok in (conditions or {}).items() if not ok]
    if bad:
        problems.append("the numbers no longer support this wording -- reword it: " + bad[0])
    if problems:
        return False, "; ".join(problems)
    return True, "every number command is defined; no result is typed by hand"


# ---------------------------------------------------------------- C3
def latex_words(text):
    """A rough word count of LaTeX text: commands removed, number commands counted as one word."""
    text = "\n".join(line.split("%")[0] for line in text.splitlines())
    text = re.sub(r"\\begin\{(figure\*?|table\*?)\}.*?\\end\{\1\}", " ", text, flags=re.S)   # counted separately
    text = re.sub(r"\\n[A-Z][A-Za-z]*", " N ", text)
    text = re.sub(r"\$[^$]*\$", " X ", text)                                       # inline maths = one word
    text = re.sub(r"\\[A-Za-z]+\*?(\[[^\]]*\])?", " ", text)
    text = re.sub(r"[{}\\&~]", " ", text)
    return len([w for w in text.split() if re.search(r"[A-Za-z0-9]", w)])


def check_length(manuscript):
    tex = Path(manuscript).read_text(encoding="utf-8")
    ab = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tex, flags=re.S)
    if not ab:
        return False, "no abstract found"
    n_abs = latex_words(ab.group(1))
    body = tex.split("\\begin{document}", 1)[-1]
    n_text = latex_words(body)
    n_single = len(re.findall(r"\\begin\{(?:figure|table)\}", body))
    n_double = len(re.findall(r"\\begin\{(?:figure|table)\*\}", body))
    n_refs = len(set(k.strip() for g in re.findall(r"\\cite[a-z]*\{([^}]*)\}", body) for k in g.split(",")))
    total = n_text + 250 * n_single + 500 * n_double + 25 * n_refs     # about 25 words per reference
    msg = (f"abstract {n_abs} words (limit 250); text {n_text} words + {n_single} single- and {n_double} "
           f"double-column figures/tables + {n_refs} references = about {total} words (limit 12,000)")
    if n_abs > 250 or total > 12000:
        return False, "too long: " + msg
    return True, msg


# ---------------------------------------------------------------- C4
def check_compiled(logs):
    for log in logs:
        log = Path(log)
        if not log.exists():
            return False, f"{log.name} not found -- compile {log.stem}.tex first (README)"
        text = log.read_text(errors="replace")
        for pattern, what in ((r"Reference `[^']*' on page \d+ undefined", "undefined reference"),
                              (r"Citation `[^']*' on page \d+ undefined", "undefined citation"),
                              (r"There were undefined references", "undefined references"),
                              (r"^Overfull \\hbox", "overfull line"),
                              (r"^! ", "LaTeX error")):
            m = re.search(pattern, text, flags=re.M)
            if m:
                return False, f"{log.name}: {what} ({m.group(0)[:60]})"
    return True, f"{len(logs)} documents compiled without errors, undefined references or overfull lines"


# ---------------------------------------------------------------- C5
def check_manuscript_refs(manuscript, bib, no_doi=None):
    no_doi = NO_DOI if no_doi is None else no_doi
    ok, msg = s1.check_references(manuscript, bib)
    if not ok:
        return False, msg
    tex = Path(manuscript).read_text(encoding="utf-8")
    cited = set()
    for group in re.findall(r"\\cite[a-z]*\{([^}]*)\}", tex):
        cited.update(k.strip() for k in group.split(","))
    bibtext = Path(bib).read_text(encoding="utf-8")
    lacking = []
    for key in sorted(cited):
        m = re.search(r"@\w+\{" + re.escape(key) + r",(.*?)\n\}", bibtext, flags=re.S)
        if m and not re.search(r"\bdoi\s*=", m.group(1), flags=re.I) and key not in no_doi:
            lacking.append(key)
    if lacking:
        return False, "cited without a DOI and not explained in NO_DOI: " + ", ".join(lacking)
    return True, f"{len(cited)} cited keys verified; all have a DOI except {len([k for k in cited if k in no_doi])} explained in NO_DOI"


# ---------------------------------------------------------------- C6
def png_size(path):
    """Width and height of a PNG file, read from its header (no extra package needed)."""
    with open(path, "rb") as f:
        head = f.read(24)
    if head[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError(f"{path} is not a PNG file")
    return struct.unpack(">II", head[16:24])


def check_figures(manuscript, figure_dir):
    tex = Path(manuscript).read_text(encoding="utf-8")
    problems, n = [], 0
    for env, body in re.findall(r"\\begin\{(figure\*?)\}(.*?)\\end\{\1\}", tex, flags=re.S):
        for opts, name in re.findall(r"\\includegraphics(\[[^\]]*\])?\{([^}]*)\}", body):
            n += 1
            path = Path(figure_dir) / name
            if not path.exists():
                problems.append(f"{name} missing")
                continue
            width_px, _ = png_size(path)
            frac = re.search(r"width=([\d.]*)\\(?:line|text)width", opts or "")
            frac = float(frac.group(1) or 1) if frac else 1.0
            inches = (7.1 if env.endswith("*") else 3.5) * frac
            if width_px / inches < 300:
                problems.append(f"{name}: {width_px / inches:.0f} dpi at {inches:.1f} in")
    if problems:
        return False, "; ".join(problems[:4])
    return True, f"all {n} figures exist and print at 300 dpi or better"


# ---------------------------------------------------------------- C7
ORDER = [r"\\title\{", r"\\keywords\{", r"\\begin\{abstract\}", r"\\section\*\{Acknowledgment\}",
         r"\\section\*\{Funding Data\}", r"\\section\*\{Conflict of Interest\}",
         r"\\section\*\{Data Availability Statement\}", r"\\begin\{nomenclature\}", r"\\bibliography\{"]


def check_asme_parts(manuscript):
    tex = Path(manuscript).read_text(encoding="utf-8")
    head = re.search(r"\\documentclass\[([^\]]*)\]\{asmejour\}", tex)
    if not head:
        return False, "the manuscript does not use the asmejour class"
    if "lineno" not in head.group(1):
        return False, "line numbers are off (ASME wants every line numbered in the first submission)"
    positions = []
    for pattern in ORDER:
        m = re.search(pattern, tex)
        if not m:
            return False, f"missing part: {pattern.replace(chr(92), '')}"
        positions.append(m.start())
    if positions != sorted(positions):
        return False, "parts are not in ASME's order"
    return True, "asmejour with line numbers; all required parts present and in ASME's order"


# ---------------------------------------------------------------- C8
def check_letter_and_stage6(letter, manuscript, run_stage6=True):
    title = re.search(r"\\title\{([^}]*)\}", Path(manuscript).read_text(encoding="utf-8")).group(1)
    title = " ".join(title.replace("\\\\", " ").split())
    text = " ".join(Path(letter).read_text(encoding="utf-8").split())
    if "Journal of Electronic Packaging" not in text:
        return False, "the cover letter does not name the journal"
    if title not in text.replace("``", "").replace("''", ""):
        return False, "the cover letter does not give the manuscript's exact title"
    if run_stage6:
        s6 = load_module("check_stage6", PROJECT_DIR / "checks" / "check_stage6.py")
        for name, func in [s6.normal_run()[0], s6.normal_run()[7]]:
            ok, msg = func()
            if not ok:
                return False, f"Stage 6 check {name} now fails: {msg}"
    return True, "cover letter names the journal and the exact title; Stage 6 C1 and C8 still pass"


# ---------------------------------------------------------------- runner
def logs():
    return [MANUSCRIPT.with_suffix(".log"), PROJECT_DIR / "paper" / "main.log", LETTER.with_suffix(".log")]


def normal_run(results_dir):
    return [
        ("C1 numbers up to date", lambda: check_numbers_current(results_dir, JOURNAL)),
        ("C2 no result typed by hand", lambda: check_no_typed_results(MANUSCRIPT, LETTER, JOURNAL)),
        ("C3 length (ASME limits)", lambda: check_length(MANUSCRIPT)),
        ("C4 compiled cleanly", lambda: check_compiled(logs())),
        ("C5 references and DOIs", lambda: check_manuscript_refs(MANUSCRIPT, BIB)),
        ("C6 figures exist, 300 dpi", lambda: check_figures(MANUSCRIPT, FIGURES)),
        ("C7 ASME parts and order", lambda: check_asme_parts(MANUSCRIPT)),
        ("C8 cover letter, Stage 6", lambda: check_letter_and_stage6(LETTER, MANUSCRIPT)),
    ]


def make_broken():
    """Write one broken copy of an input per check into checks/broken_inputs/stage7/."""
    BROKEN.mkdir(parents=True, exist_ok=True)
    tex = MANUSCRIPT.read_text(encoding="utf-8")
    # C1: one number changed by hand in a copy of numbers.tex
    (BROKEN / "journal").mkdir(exist_ok=True)
    for f in ("numbers.tex", "tab_j_design.tex", "tab_j_validation.tex"):
        shutil.copy(JOURNAL / f, BROKEN / "journal" / f)
    nums = (BROKEN / "journal" / "numbers.tex").read_text(encoding="utf-8")
    nums = re.sub(r"(\\newcommand\{\\nBaseHot\}\{)([^}]*)", lambda m: m.group(1) + "99.99", nums)
    (BROKEN / "journal" / "numbers.tex").write_text(encoding="utf-8", data=nums)
    # C2: a result typed by hand instead of its command
    (BROKEN / "typed.tex").write_text(encoding="utf-8", data=tex.replace("\\nBaseHot~$^\\circ$C", "21.61~$^\\circ$C", 1))
    # C3: an abstract of 300 words
    (BROKEN / "long.tex").write_text(encoding="utf-8", data=re.sub(r"(\\begin\{abstract\})", r"\1 " + "word " * 300, tex, count=1))
    # C4: a log with an undefined reference into the supplement
    (BROKEN / "bad.log").write_text(encoding="utf-8", data="LaTeX Warning: Reference `S-sec:nothere' on page 3 undefined on input line 9.\n")
    # C5: a cited work without a DOI (removed from the allowed list)
    # C6: a figure only 600 pixels wide
    (BROKEN / "figures").mkdir(exist_ok=True)
    png = bytearray(b"\x89PNG\r\n\x1a\n" + b"\x00\x00\x00\rIHDR" + struct.pack(">II", 600, 400) + b"\x08\x02\x00\x00\x00")
    for name in re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]*)\}", tex):
        shutil.copy(FIGURES / name, BROKEN / "figures" / name)
    (BROKEN / "figures" / "fig_s4_3d.png").write_bytes(bytes(png))
    # C7: the Funding Data section moved after the Data Availability Statement
    fund = "\\section*{Funding Data}\nThis research received no external funding.\n\n"
    moved = tex.replace(fund, "", 1).replace("\\begin{nomenclature}", fund + "\\begin{nomenclature}", 1)
    (BROKEN / "order.tex").write_text(encoding="utf-8", data=moved)
    # C8: a cover letter with an old title
    (BROKEN / "letter.tex").write_text(encoding="utf-8", data=LETTER.read_text(encoding="utf-8").replace("Hot Spots and Wasted Air", "Hot Spots and Lost Air"))


def broken_run(results_dir):
    make_broken()
    no_doi_short = {k: v for k, v in NO_DOI.items() if k != "herrlin2005"}   # one explanation removed
    return [
        ("C1 numbers (one changed by hand)", lambda: check_numbers_current(results_dir, BROKEN / "journal"), "out of date"),
        ("C2 typed result", lambda: check_no_typed_results(BROKEN / "typed.tex", LETTER, JOURNAL), "typed by hand"),
        ("C2b wording no longer true (hot-aisle tiles change RTI)", lambda: check_no_typed_results(
            MANUSCRIPT, LETTER, JOURNAL, {"Sec 3.6: tiles in the hot aisles leave RTI within 0.5 points": False}), "reword"),
        ("C3 length (300-word abstract)", lambda: check_length(BROKEN / "long.tex"), "too long"),
        ("C4 compiled (undefined supplement reference)", lambda: check_compiled([BROKEN / "bad.log"]), "undefined reference"),
        ("C5 references (a missing DOI not explained)",
         lambda: check_manuscript_refs(MANUSCRIPT, BIB, no_doi_short), "without a DOI"),
        ("C6 figures (600 px wide)", lambda: check_figures(MANUSCRIPT, BROKEN / "figures"), "dpi"),
        ("C7 ASME order (funding moved)", lambda: check_asme_parts(BROKEN / "order.tex"), "order"),
        ("C8 cover letter (old title)",
         lambda: check_letter_and_stage6(BROKEN / "letter.tex", MANUSCRIPT, run_stage6=False), "exact title"),
    ]


def main():
    demo = "--demo-broken" in sys.argv
    results_dir = PROJECT_DIR / "results"
    if "--results" in sys.argv:
        results_dir = Path(sys.argv[sys.argv.index("--results") + 1])
    checks = broken_run(results_dir) if demo else normal_run(results_dir)
    print("=" * 78)
    print(" STAGE 7 CHECKS" + ("  --  DEMO WITH BROKEN INPUTS (each should FAIL)" if demo else ""))
    print("=" * 78)
    results = []
    for name, func, *expect in checks:
        expect = expect[0] if expect else None
        try:
            ok, msg = func()
        except Exception as err:
            ok, msg = False, f"crashed: {type(err).__name__}: {err}"
            if demo:
                ok = True                     # a crash does NOT count as catching the fault
        if demo and not ok and expect and expect not in msg:
            msg += f"   <-- failed, but not with the expected message ('{expect}')"
            ok = True
        results.append(ok)
        print(f" [{'PASS' if ok else 'FAIL'}] {name}\n        {msg}")
    print("=" * 78)
    if demo:
        if not any(results):
            print(f" ALL CHECKS CAUGHT THE FAULT ({len(results)}/{len(results)} failed as intended)")
            sys.exit(0)
        print(f" WARNING: {results.count(True)} check(s) did NOT catch their fault")
        sys.exit(1)
    if all(results):
        print(f" ALL {len(results)} CHECKS PASSED")
        sys.exit(0)
    print(f" {results.count(False)} CHECK(S) FAILED -- fix before submitting")
    sys.exit(1)


if __name__ == "__main__":
    main()
