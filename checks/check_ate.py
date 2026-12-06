"""
check_ate.py -- checks of the Applied Thermal Engineering (Elsevier) submission.

It re-uses the Stage 7 checks (checks/check_stage7.py) on the Elsevier files and adds the checks of
Elsevier's own rules.

  A1  numbers.tex and the journal tables are up to date with the results          (Stage 7 check C1)
  A2  no result typed by hand in the manuscript, letter or highlights               (Stage 7 check C2)
  A3  front matter: abstract at most 250 words, 1 to 7 keywords
  A4  highlights: 3 to 5 bullets, each at most 85 characters (spaces included); writes ate_highlights.txt
  A5  the manuscript, highlights, cover letter and supplement compiled cleanly      (Stage 7 check C4)
  A6  every cited work is in references.bib, with a DOI or a reason                 (Stage 7 check C5)
  A7  every figure exists and prints at 300 dpi or better                           (Stage 7 check C6)
  A8  Elsevier's declarations are present, in order, with the AI declaration directly above the references,
      and the use of AI in the research is described in the Methods
  A9  the cover letter gives the exact title and mentions the AI declaration

Run (from the project folder):
    python checks/check_ate.py                  # normal run
    python checks/check_ate.py --demo-broken    # every check is fed a broken input and must FAIL
"""
import re
import sys
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
JOURNAL = PROJECT_DIR / "paper" / "journal"
MANUSCRIPT = JOURNAL / "ate_manuscript.tex"
LETTER = JOURNAL / "ate_cover_letter.tex"
HIGHLIGHTS = JOURNAL / "ate_highlights.tex"
BROKEN = PROJECT_DIR / "checks" / "broken_inputs" / "ate"

# the Stage 7 checks, loaded as a module so that their code is used unchanged
sys.path.insert(0, str(PROJECT_DIR / "checks"))
import check_stage7 as s7      # noqa: E402

# Elsevier's declarations, in the order of the manuscript; the AI declaration must come last, just above the references
DECLARATIONS = [r"\section*{CRediT authorship contribution statement}",
                r"\section*{Declaration of competing interest}",
                r"\section*{Funding}",
                r"\section*{Data availability}",
                r"\section{Supplementary data}",
                r"\section*{Declaration of generative AI and AI-assisted technologies in the writing process}",
                r"\bibliography{"]


def numbers():
    """The value of every result command, read from numbers.tex."""
    text = (JOURNAL / "numbers.tex").read_text(encoding="utf-8")
    return dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]*)\}", text))


def plain(tex, values):
    """A LaTeX snippet as the reader sees it: result commands replaced by their values, markup removed."""
    tex = re.sub(r"\\(n[A-Z][A-Za-z]*)(\{\})?", lambda m: values.get(m.group(1), "??"), tex)
    tex = tex.replace("~", " ").replace("--", "-").replace("\\%", "%")
    tex = re.sub(r"\$([^$]*)\$", r"\1", tex)
    tex = re.sub(r"\\[A-Za-z]+\*?", "", tex)
    tex = tex.replace("{", "").replace("}", "")
    return " ".join(tex.split())


# ---------------------------------------------------------------- A3
def check_front(manuscript):
    tex = Path(manuscript).read_text(encoding="utf-8")
    ab = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tex, flags=re.S)
    kw = re.search(r"\\begin\{keyword\}(.*?)\\end\{keyword\}", tex, flags=re.S)
    if not ab or not kw:
        return False, "abstract or keyword environment missing"
    n_abs = s7.latex_words(ab.group(1))
    n_kw = len([k for k in kw.group(1).split(r"\sep") if k.strip()])
    msg = f"abstract {n_abs} words (limit 250); {n_kw} keywords (1 to 7)"
    if n_abs > 250 or not 1 <= n_kw <= 7:
        return False, "front matter outside the limits: " + msg
    return True, msg


# ---------------------------------------------------------------- A4
def check_highlights(highlights, write_txt=True):
    tex = Path(highlights).read_text(encoding="utf-8")
    items = re.findall(r"\\item\s+(.*?)(?=\\item|\\end\{itemize\})", tex, flags=re.S)
    values = numbers()
    bullets = [plain(i, values) for i in items]
    if not 3 <= len(bullets) <= 5:
        return False, f"{len(bullets)} highlights (Elsevier asks for 3 to 5)"
    long = [b for b in bullets if len(b) > 85]
    if long:
        return False, f"highlight too long ({len(long[0])} characters, limit 85): {long[0]}"
    if any("??" in b for b in bullets):
        return False, "a highlight uses a number command that numbers.tex does not define"
    if write_txt:   # the editable file Elsevier asks for
        Path(highlights).with_suffix(".txt").write_text(encoding="utf-8", data="Highlights\n" + "\n".join("- " + b for b in bullets) + "\n")
    return True, f"{len(bullets)} highlights, longest {max(map(len, bullets))} characters; ate_highlights.txt written"


# ---------------------------------------------------------------- A8
def check_declarations(manuscript):
    tex = Path(manuscript).read_text(encoding="utf-8")
    pos = []
    for d in DECLARATIONS:
        i = tex.find(d)
        if i < 0:
            return False, f"missing: {d}"
        pos.append(i)
    if pos != sorted(pos):
        return False, "the declarations are not in the expected order (AI declaration last, just above the references)"
    between = tex[pos[-2]:pos[-1]]
    if r"\section" in between[10:]:
        return False, "a section sits between the AI declaration and the references"
    if r"\paragraph{Use of AI tools in the research.}" not in tex:
        return False, "the Methods do not describe the use of AI in the research (Elsevier asks for it there)"
    return True, "CRediT, competing interest, funding, data availability, supplementary data and AI declaration present, in order"


# ---------------------------------------------------------------- A9
def check_letter(letter, manuscript):
    title = re.search(r"\\title\{(.*?)\}\n", Path(manuscript).read_text(encoding="utf-8"), flags=re.S).group(1)
    text = " ".join(Path(letter).read_text(encoding="utf-8").split())
    if " ".join(title.split()) not in text:
        return False, "the cover letter does not give the manuscript's exact title"
    if "AI" not in text:
        return False, "the cover letter does not mention the use of AI"
    return True, "the cover letter gives the exact title and mentions the AI declaration"


# ---------------------------------------------------------------- runner
def logs():
    return [MANUSCRIPT.with_suffix(".log"), HIGHLIGHTS.with_suffix(".log"), LETTER.with_suffix(".log"),
            PROJECT_DIR / "paper" / "main.log"]


def normal_run(results_dir):
    return [
        ("A1 numbers up to date", lambda: s7.check_numbers_current(results_dir, JOURNAL)),
        ("A2 no result typed by hand", lambda: s7.check_no_typed_results(MANUSCRIPT, LETTER, JOURNAL)),
        ("A3 front matter (abstract, keywords)", lambda: check_front(MANUSCRIPT)),
        ("A4 highlights", lambda: check_highlights(HIGHLIGHTS)),
        ("A5 compiled cleanly", lambda: s7.check_compiled(logs())),
        ("A6 references and DOIs", lambda: s7.check_manuscript_refs(MANUSCRIPT, s7.BIB)),
        ("A7 figures exist, 300 dpi", lambda: s7.check_figures(MANUSCRIPT, s7.FIGURES)),
        ("A8 Elsevier declarations", lambda: check_declarations(MANUSCRIPT)),
        ("A9 cover letter", lambda: check_letter(LETTER, MANUSCRIPT)),
    ]


def make_broken():
    """One broken copy of an input per new check, in checks/broken_inputs/ate/."""
    BROKEN.mkdir(parents=True, exist_ok=True)
    tex = MANUSCRIPT.read_text(encoding="utf-8")
    (BROKEN / "typed.tex").write_text(encoding="utf-8", data=tex.replace("\\nPhiNineOpenHot~$^\\circ$C", "28.58~$^\\circ$C", 1))
    (BROKEN / "keywords.tex").write_text(encoding="utf-8", data=tex.replace(r"\begin{keyword}", r"\begin{keyword} a \sep b \sep c \sep", 1))
    hl = HIGHLIGHTS.read_text(encoding="utf-8")
    (BROKEN / "hl_long.tex").write_text(encoding="utf-8", data=hl.replace("cannot remove it", "cannot remove it, however carefully the room is laid out", 1))
    (BROKEN / "hl_few.tex").write_text(encoding="utf-8", data=re.sub(r"\\item .*\n", "", hl, count=3))
    (BROKEN / "bad.log").write_text(encoding="utf-8", data="! Undefined control sequence.\n")
    ai = r"\section*{Declaration of generative AI and AI-assisted technologies in the writing process}"
    (BROKEN / "noai.tex").write_text(encoding="utf-8", data=tex.replace(ai, r"\section*{Note}", 1))
    block = tex[tex.index(r"\section*{Data availability}"):tex.index(r"\appendix")]
    (BROKEN / "order.tex").write_text(encoding="utf-8", data=tex.replace(block, "", 1).replace(r"\bibliographystyle", block + r"\bibliographystyle", 1))
    (BROKEN / "letter.tex").write_text(encoding="utf-8", data=LETTER.read_text(encoding="utf-8").replace("Hot Spots and Wasted Air", "Hot Spots and Lost Air"))


def broken_run(results_dir):
    make_broken()
    return [
        ("A2 typed result", lambda: s7.check_no_typed_results(BROKEN / "typed.tex", LETTER, JOURNAL), "typed by hand"),
        ("A3 keywords (10 of them)", lambda: check_front(BROKEN / "keywords.tex"), "outside the limits"),
        ("A4 highlights (one of 112 characters)", lambda: check_highlights(BROKEN / "hl_long.tex", False), "too long"),
        ("A4b highlights (only 2)", lambda: check_highlights(BROKEN / "hl_few.tex", False), "3 to 5"),
        ("A5 compiled (LaTeX error)", lambda: s7.check_compiled([BROKEN / "bad.log"]), "LaTeX error"),
        ("A8 declarations (AI declaration removed)", lambda: check_declarations(BROKEN / "noai.tex"), "missing"),
        ("A8b declarations (data availability moved below the AI declaration)",
         lambda: check_declarations(BROKEN / "order.tex"), "order"),
        ("A9 cover letter (old title)", lambda: check_letter(BROKEN / "letter.tex", MANUSCRIPT), "exact title"),
    ]


def main():
    demo = "--demo-broken" in sys.argv
    results_dir = PROJECT_DIR / "results"
    if "--results" in sys.argv:
        results_dir = Path(sys.argv[sys.argv.index("--results") + 1])
    checks = broken_run(results_dir) if demo else normal_run(results_dir)
    print("=" * 78)
    print(" APPLIED THERMAL ENGINEERING CHECKS" + ("  --  DEMO WITH BROKEN INPUTS (each should FAIL)" if demo else ""))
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
