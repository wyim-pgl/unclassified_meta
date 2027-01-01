"""Build the algorithm pages of the wiki from the README.md of each slide folder.

    python wiki/figures/build_pages.py

Writes wiki/Algorithms.md (all slides with their captions) and one page per group, wiki/Algorithms-<n>-<slug>.md
(each slide with its steps, code locations and limits), and the same pages in Korean under wiki/ko/ from the
README.ko.md of each slide. Edit the slide READMEs, not the generated pages.
"""
from __future__ import annotations

import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
WIKI = HERE.parent

GROUPS = [
    ("1", "Overview-sealing-and-preprocessing", "Overview, sealed folders and Stage 1",
     "The whole workflow on one slide, the seal that connects the steps, and read cleaning.",
     ["alg01_overview", "alg02_seal_verify", "alg03_preprocess"]),
    ("2", "Classification-and-assembly", "Stages 2 and 3: classification, thresholds, assembly",
     "How a read becomes classified or unclassified, how the thresholds are checked, and what happens to the "
     "unclassified reads.",
     ["alg04_classify_thresholds", "alg05_assemble_classify_contigs", "alg06_readback_paf_cover"]),
    ("3", "Panel-and-EM", "Stage 4: panel, equivalence classes, EM and its uncertainty",
     "How assembled contigs become countable features and how reads that fit several features are assigned.",
     ["alg07_panel_build", "alg08_equivalence_classes", "alg09_em_assignment", "alg10_imputation_bootstrap"]),
    ("4", "Taxa-tables", "Stage 4: taxa tables, joint EM, effective abundance, panel taxonomy",
     "How classifier reads and panel reads end in one table per rank.",
     ["alg11_taxa_table_merge", "alg12_joint_em", "alg13_effective_abundance", "alg14_panel_taxonomy"]),
    ("5", "Statistics", "Stage 5: bleed floor, detection, differential abundance, robustness",
     "From a count table to a tested difference between groups.",
     ["alg15_bleed_floor", "alg16_detection_structural_zero", "alg17_da_ancombc2_mi", "alg18_robustness"]),
    ("6", "Learned-models", "Learned models: evidence layers and benchmarks",
     "Each learned model is an added layer that is compared with the existing rule on held-out data.",
     ["alg19_learned_unhit_classification", "alg20_contig_bin", "alg21_recovery_confidence",
      "alg22_sample_selection", "alg23_qc_anomaly"]),
    ("7", "Native-helpers-and-benchmarks", "Rust helpers and benchmarks",
     "The optional Rust helpers, how they compare with the Python code, and two benchmarks.",
     ["alg24_native_helpers", "alg25_engine_agreement_speed", "alg26_metapangenome", "alg27_zymo_benchmark"]),
]


GROUPS_KO = {
    "1": ("전체 흐름, 봉인된 폴더, Stage 1",
          "workflow 전체를 한 장에 담은 그림, 단계를 잇는 seal, 그리고 read 정리."),
    "2": ("Stage 2와 3: 분류, threshold, assembly",
          "read가 classified 또는 unclassified가 되는 과정, threshold를 확인하는 방법, unclassified read의 처리."),
    "3": ("Stage 4: panel, equivalence class, EM과 불확실성",
          "assembly로 얻은 contig가 셀 수 있는 feature가 되는 과정과, 여러 feature에 맞는 read를 배정하는 방법."),
    "4": ("Stage 4: taxa table, joint EM, effective abundance, panel taxonomy",
          "classifier 쪽 read와 panel 쪽 read가 rank별 table 하나로 모이는 과정."),
    "5": ("Stage 5: bleed floor, detection, differential abundance, robustness",
          "count table에서 group 사이의 검정된 차이까지."),
    "6": ("학습 모델: 증거 층과 benchmark",
          "학습 모델은 모두 덧붙이는 층이고, held-out 자료에서 기존 규칙과 비교한다."),
    "7": ("Rust helper와 benchmark",
          "선택 사항인 Rust helper, Python 코드와의 비교, 그리고 benchmark 두 가지."),
}

TEXT = {
    "en": {"readme": "README.md", "caption": "Caption", "steps": "## Steps", "out": WIKI, "up": "",
           "crumb": "Algorithms", "files": "Files: [`figures/{n}/`]({up}figures/{n}) (input data, script, PNG, PDF, SVG)."},
    "ko": {"readme": "README.ko.md", "caption": "그림 설명", "steps": "## 단계", "out": WIKI / "ko", "up": "../",
           "crumb": "알고리즘", "files": "파일: [`figures/{n}/`]({up}figures/{n}) (입력 data, script, PNG, PDF, SVG)."},
}


def read_slide(name: str, lang: str = "en") -> dict:
    t = TEXT[lang]
    text = (HERE / name / t["readme"]).read_text()
    title = re.search(r"^# (.+)$", text, re.M).group(1).strip()
    caption = re.search(r"\*\*" + t["caption"] + r"\.\*\*\s*(.+?)(?=\n\s*\n)", text, re.S).group(1).strip()
    body = text[text.index(t["steps"]):] if t["steps"] in text else ""
    body = re.sub(r"^!\[.*\]\(.*\)\s*$", "", body, flags=re.M)             # the page places the image itself
    body = re.sub(r"^## ", "#### ", body, flags=re.M)
    return {"name": name, "title": title, "caption": " ".join(caption.split()), "body": body.strip()}


def anchor(title: str) -> str:
    """The anchor GitHub gives a heading: lower case, punctuation removed, blanks to hyphens (Korean kept)."""
    return re.sub(r"[^\w -]", "", title.lower()).replace(" ", "-")


INTRO = {
    "en": ["## Introduction", "",
           "These pages explain the algorithms of `unclassified-meta` one slide at a time. Every slide follows "
           "a small example with numbers that can be checked by hand, from the input of a step to its output.",
           "",
           "* One slide per algorithm, 16:9, ready to be shown in a lab meeting.",
           "* The numbers on a slide are computed by its script from the files in its `input/` folder.",
           "* Names, options and defaults were read from the code. Where the code and the README differ, the "
           "slide follows the code and the page says so under Limits.",
           "* Each slide links to a page with the steps in words and the functions that implement them.",
           "", "[한국어](ko/Algorithms.md)", "", "## Slides", ""],
    "ko": ["## 소개", "",
           "이 페이지들은 `unclassified-meta`의 알고리즘을 그림 한 장씩으로 설명한다. 그림마다 손으로 확인할 수 있는 "
           "작은 숫자 예제를 한 단계의 입력에서 출력까지 따라간다.",
           "",
           "* 알고리즘 하나에 그림 한 장이고, 16:9라서 랩 미팅에 바로 띄울 수 있다.",
           "* 그림의 숫자는 각 그림의 script가 `input/` 폴더의 파일에서 계산한다.",
           "* 이름, 옵션, 기본값은 코드에서 읽었다. 코드와 README가 다르면 그림은 코드를 따르고, 그 사실을 "
           "한계 절에 적는다.",
           "* 그림마다 단계를 글로 풀고 구현 함수를 적은 페이지로 이어진다.",
           "* 그림 안의 글자는 영어다.",
           "", "[English](../Algorithms.md)", "", "## 그림", ""],
}
OUTRO = {
    "en": ["## How the slides are made", "",
           "Each slide has its own folder under [`figures/`](figures) with the input data, the script and the "
           "outputs. The script reads only `input/` and writes the PNG, PDF and SVG again when it is run. "
           "The drawing rules are in [`figures/slide_style.py`](figures/slide_style.py), and "
           "[`figures/build_pages.py`](figures/build_pages.py) builds these pages from the README of each "
           "slide.", "",
           "```console", "python wiki/figures/alg09_em_assignment/alg09_em_assignment.py",
           "python wiki/figures/build_pages.py", "```", ""],
    "ko": ["## 그림을 만드는 방법", "",
           "그림마다 [`figures/`](../figures) 아래에 자기 폴더가 있고, 그 안에 입력 data, script, 출력이 있다. "
           "script는 `input/`만 읽고, 실행하면 PNG, PDF, SVG를 다시 쓴다. 그리는 규칙은 "
           "[`figures/slide_style.py`](../figures/slide_style.py)에 있고, "
           "[`figures/build_pages.py`](../figures/build_pages.py)가 각 그림의 `README.md`와 `README.ko.md`에서 "
           "이 페이지들을 만든다.", "",
           "```console", "python wiki/figures/alg09_em_assignment/alg09_em_assignment.py",
           "python wiki/figures/build_pages.py", "```", ""],
}


GLOSS = re.compile(r"(?<=[A-Za-z])\(([^()`\d]*[가-힣][^()`\d]*)\)")


def gloss_once(text: str, seen: set) -> str:
    """Korean pages: a term keeps its gloss in parentheses only the first time the gloss occurs on the page."""
    def keep_first(m: re.Match) -> str:
        if m.group(1) in seen:
            return ""
        seen.add(m.group(1))
        return m.group(0)
    parts = re.split(r"(`[^`]*`)", text)                                    # code spans are left alone
    return "".join(q if q.startswith("`") else GLOSS.sub(keep_first, q) for q in parts)


def build(lang: str) -> None:
    t = TEXT[lang]
    up, out_dir = t["up"], t["out"]
    out_dir.mkdir(exist_ok=True)
    index = list(INTRO[lang])
    index_seen: set = set()
    for num, slug, head, lead, names in GROUPS:
        if lang == "ko":
            head, lead = GROUPS_KO[num]
        page = f"Algorithms-{num}-{slug}.md"
        slides = [read_slide(n, lang) for n in names]
        if lang == "ko":
            seen: set = set()
            for sl in slides:                                               # caption first: it comes first on the page
                sl["page_caption"] = gloss_once(sl["caption"], seen)
                sl["body"] = gloss_once(sl["body"], seen)
            for sl in slides:
                sl["caption"] = gloss_once(sl["caption"], index_seen)
        else:
            for sl in slides:
                sl["page_caption"] = sl["caption"]
        index += [f"### {head}", "", lead, ""]
        out = [f"[{t['crumb']}](Algorithms.md) / {head}", "", lead, ""]
        out += [f"* [{s['title']}](#{anchor(s['title'])})" for s in slides] + [""]
        for s in slides:
            png = f"{up}figures/{s['name']}/{s['name']}.png"
            index += [f"#### [{s['title']}]({page}#{anchor(s['title'])})", "",
                      f"[![{s['title']}]({png})]({page}#{anchor(s['title'])})", "", s["caption"], ""]
            out += [f"## {s['title']}", "", f"![{s['title']}]({png})", "", s["page_caption"], "", s["body"], "",
                    t["files"].format(n=s["name"], up=up), ""]
        (out_dir / page).write_text("\n".join(out).rstrip() + "\n")
    index += OUTRO[lang]
    (out_dir / "Algorithms.md").write_text("\n".join(index).rstrip() + "\n")


def main() -> None:
    names = [n for g in GROUPS for n in g[4]]
    missing = [n for n in names if not (HERE / n / "README.md").exists() or not (HERE / n / f"{n}.png").exists()]
    if missing:
        raise SystemExit(f"slides without README.md or PNG: {', '.join(missing)}")
    build("en")
    no_ko = [n for n in names if not (HERE / n / "README.ko.md").exists()]
    if no_ko:
        print(f"Korean pages not built; README.ko.md missing for: {', '.join(no_ko)}")
    else:
        build("ko")
    print(f"{len(names)} slides on {len(GROUPS)} pages")


if __name__ == "__main__":
    main()
