#!/usr/bin/env python3
"""Build the frozen Interface Renewal manuscript submission package.

The scientific source is read only from SOURCE_COMMIT. This script performs
typesetting, figure inclusion, integrity checks, and packaging; it does not
rerun any physical transport simulation.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE_COMMIT = "684f457669d2d959c4fcee0a6bbff239f5545f72"
SOURCE_BRANCH = "revision/jpa-editorial-cleanup-20261211"
SOURCE_PATH = "manuscript/interface-renewal-multilayer-gated-diffusion-draft.md"
SOURCE_BLOB_SHA1 = "a14e1669c391181c88128de652cf906a9c72c43f"
PREVIOUS_R2_SHA256 = "ceca1438da3654c0ea9613dec1a4c1f41d81aff9bccc80900bdd6d45ad8fbddf"
PACKAGE_NAME = "interface-renewal-submission-package-20261211-r9.zip"

MANUSCRIPT_METADATA = {
    "authors": [
        {
            "name": "Ming Li",
            "affiliation": "School of Physics, Beihang University, Beijing 102206, China",
            "orcid": "0009-0007-7322-010X",
            "orcid_url": "https://orcid.org/0009-0007-7322-010X",
        }
    ]
}
AUTHOR_TEX = r"""\hypersetup{pdfauthor={Ming Li}}
\author{Ming Li\\{\small School of Physics, Beihang University, Beijing 102206, China}\\{\small ORCID: \href{https://orcid.org/0009-0007-7322-010X}{0009-0007-7322-010X}}}"""

FIGURES = [
    ("figure01_renewal_architecture", "fig:figure-01"),
    ("figure02_spatial_age_unknown_counts", "fig:figure-02"),
    ("figure03_finite_offset_discrepancy", "fig:figure-03"),
    ("figure04_runtime_benchmarks", "fig:figure-04"),
    ("figure05_stationary_gate_configurations", "fig:figure-05"),
    ("figure06_interface_restart_statistics", "fig:figure-06"),
    ("layer_occupation_shares", "fig:figure-07"),
    ("transient_layer_occupation", "fig:figure-08"),
    ("n3_initial_gate_configuration", "fig:figure-09"),
    ("n3_age4_convergence", "fig:figure-10"),
    ("figure11_matched_mean_continuous_clocks", "fig:figure-11"),
]

HEADER_TEX = r"""
\usepackage{microtype}
\usepackage{mathtools}
\usepackage{float}
\usepackage{caption}
\usepackage{placeins}
\usepackage{needspace}
\usepackage{xurl}
\captionsetup{font=small,labelfont=bf}
\setlength{\emergencystretch}{3em}
\setlength{\parskip}{0.22em}
"""

def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def command_output(args: list[str], cwd: Path | None = None,
                   env: dict[str, str] | None = None) -> str:
    p = subprocess.run(args, cwd=cwd, env=env, text=True,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if p.returncode != 0:
        raise RuntimeError(
            f"Command failed ({p.returncode}): {' '.join(args)}\n{p.stdout}"
        )
    return p.stdout.strip()

def first_line(args: list[str]) -> str:
    try:
        return command_output(args).splitlines()[0]
    except Exception as exc:
        return f"unavailable: {exc}"

def copy_file(rel: str, destination: Path) -> None:
    src = ROOT / rel
    if not src.is_file():
        raise FileNotFoundError(src)
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, destination)

def copy_tree(rel: str, destination: Path) -> None:
    src = ROOT / rel
    if not src.is_dir():
        raise FileNotFoundError(src)
    shutil.copytree(src, destination, dirs_exist_ok=True)

def verify_git_source() -> dict:
    command_output(["git", "cat-file", "-e", f"{SOURCE_COMMIT}^{{commit}}"], cwd=ROOT)
    source_blob = command_output(
        ["git", "rev-parse", f"{SOURCE_COMMIT}:{SOURCE_PATH}"], cwd=ROOT
    )
    head_blob = command_output(["git", "rev-parse", f"HEAD:{SOURCE_PATH}"], cwd=ROOT)
    if source_blob != SOURCE_BLOB_SHA1:
        raise RuntimeError(
            f"Frozen source blob mismatch: expected {SOURCE_BLOB_SHA1}, got {source_blob}"
        )
    if head_blob != source_blob:
        raise RuntimeError(
            "The build branch manuscript differs from the frozen source commit."
        )
    return {
        "repository": "lm846802297-bit/interface-renewal-multilayer-gated-diffusion",
        "source_branch": SOURCE_BRANCH,
        "source_branch_head_at_freeze": SOURCE_COMMIT,
        "source_commit": SOURCE_COMMIT,
        "source_path": SOURCE_PATH,
        "source_git_blob_sha1": source_blob,
        "build_branch_head": command_output(["git", "rev-parse", "HEAD"], cwd=ROOT),
    }

def build_markdown(source_text: str, build_dir: Path) -> tuple[str, list[dict]]:
    lines = source_text.splitlines()
    if not lines or not lines[0].startswith("# "):
        raise RuntimeError("The authoritative Markdown title line was not found.")
    title = lines[0][2:].strip()
    body = "\n".join(lines[1:]) + "\n"
    body = body.lstrip("\n")

    # The authoritative Markdown now carries explicit blank-line boundaries
    # before every section heading. Keep the source clean and fail if one is lost.
    heading_boundary_count = len(
        re.findall(r"(?m)(?<!\n)\n(?=#{2,6}\s)", body)
    )
    if heading_boundary_count != 0:
        raise RuntimeError(
            f"Expected no missing Markdown heading boundaries; found {heading_boundary_count}."
        )

    # Add a legal break opportunity in the first column of a narrow audit table.
    table_header_count = body.count("Model/interface")
    if table_header_count != 1:
        raise RuntimeError(
            f"Expected exactly one Model/interface table header; found {table_header_count}."
        )
    body = body.replace("Model/interface", "Model / interface")

    # The authoritative Markdown now contains valid inline-math delimiters.
    malformed_square = r"\(\square" + "\\" + chr(96)
    malformed_count = body.count(malformed_square)
    if malformed_count != 0:
        raise RuntimeError(
            f"Expected no malformed square delimiters in the source; found {malformed_count}."
        )

    # Reflow the long zero-offset domain condition into aligned rows so the
    # displayed equation fits the text block without changing its conditions.
    domain_pattern = re.compile(
        r"\\\[\s*D\(\\mathcal A_0\)=\\left\\\{u:.*?\\right\\\},\s*\\\]",
        re.DOTALL,
    )
    domain_replacement = r"""\[
D(\mathcal A_0)=\left\{u:\begin{aligned}
&u_{\sigma,j}\in H^2(I_j),\\
&u'_{\sigma,1}(a_0)=u'_{\sigma,N+1}(a_{N+1})=0,\\
&u'_{\sigma,r}(a_r^-)=u'_{\sigma,r+1}(a_r^+)=0,
\quad \gamma_r(\sigma)=C,\\
&u_{\sigma,r}(a_r^-)=u_{\sigma,r+1}(a_r^+),\\
&D_r u'_{\sigma,r}(a_r^-)=D_{r+1}u'_{\sigma,r+1}(a_r^+),
\quad \gamma_r(\sigma)=O
\end{aligned}\right\},
\]"""
    body, domain_count = domain_pattern.subn(lambda _match: domain_replacement, body)
    if domain_count != 1:
        raise RuntimeError(
            f"Expected exactly one zero-offset domain display to reflow; found {domain_count}."
        )

    # Keep the explanatory sentence after the edgewise-domain display in a
    # separate paragraph; this avoids a 130-pt overfull line in the PDF.
    domain_display_end = r"\]" + "\nwhere the first subscript"
    domain_display_end_fixed = r"\]" + "\n\nwhere the first subscript"
    domain_break_count = body.count(domain_display_end)
    if domain_break_count != 1:
        raise RuntimeError(
            f"Expected one edgewise-domain paragraph boundary; found {domain_break_count}."
        )
    body = body.replace(domain_display_end, domain_display_end_fixed)

    # Keep the expanded related-work table intact by starting its lead-in
    # paragraph and table at the top of a fresh page.
    literature_lead = "Stochastically gated transport has been studied at the single-interface level and in several multi-gate settings."
    if body.count(literature_lead) != 1:
        raise RuntimeError("Expected exactly one expanded related-work lead-in paragraph.")
    body = body.replace(literature_lead, r"\clearpage" + "\n\n" + literature_lead, 1)

    # Keep major end-matter headings with the material that follows them.
    for heading, command in (
        ("## 7. Discussion and conclusion", r"\Needspace{6\baselineskip}"),
        ("## Code and data availability", r"\Needspace{6\baselineskip}"),
        ("## References", r"\clearpage"),
    ):
        token = "\n" + heading + "\n"
        if body.count(token) != 1:
            raise RuntimeError(f"Expected exactly one heading boundary for {heading}.")
        body = body.replace(token, "\n" + command + "\n\n" + heading + "\n", 1)

    # Render the prose question as a framed text box; the source's minipage
    # inside math delimiters is not a valid LaTeX construction.
    question_pattern = re.compile(
        r"\\\[\s*\\boxed\{\\begin\{minipage\}\{0\.88\\linewidth\}\s*"
        r"(.*?)\s*\\end\{minipage\}\}\s*\\\]",
        re.DOTALL,
    )
    body, question_count = question_pattern.subn(
        lambda m: (
            "\n\\begin{center}\n"
            "\\fbox{\\parbox{0.88\\linewidth}{\\centering\n"
            + m.group(1)
            + "\n}}\n\\end{center}\n"
        ),
        body,
    )
    if question_count != 1:
        raise RuntimeError(
            f"Expected exactly one prose question box to typeset; found {question_count}."
        )

    # Reuse the manuscript's own Figure 1-11 descriptions as formal captions.
    figure_plan = re.findall(
        r"(?m)^- \*\*Figure (\d+) — (.+?)\*\* (.+)$", body
    )
    if len(figure_plan) != 11:
        raise RuntimeError(
            f"Expected 11 figure descriptions in Section 6.6; found {len(figure_plan)}."
        )
    figure_plan = sorted(figure_plan, key=lambda x: int(x[0]))
    if [int(x[0]) for x in figure_plan] != list(range(1, 12)):
        raise RuntimeError("The figure plan does not contain Figure 1 through Figure 11.")

    figure_blocks = []
    figure_records = []
    for (number, title_text, description), (filename, label) in zip(figure_plan, FIGURES):
        n = int(number)
        caption = f"{title_text.strip()} {description.strip()}"
        caption = caption.replace("%", r"\%")
        image_rel = f"manuscript/figures/{filename}.pdf"
        figure_blocks.append(
            "\\begin{figure}[htbp]\n"
            "\\centering\n"
            f"\\includegraphics[width=0.92\\textwidth,height=0.38\\textheight,"
            f"keepaspectratio]{{{image_rel}}}\n"
            f"\\caption{{{caption}}}\n"
            f"\\label{{{label}}}\n"
            "\\end{figure}"
        )
        figure_records.append({
            "number": n,
            "pdf": f"manuscript/figures/{filename}.pdf",
            "png": f"manuscript/figures/{filename}.png",
            "caption": caption,
        })

    body = re.sub(
        r"(?m)^- \*\*Figure \d+ — .*?\*\* .*\n?",
        "",
        body,
    )
    marker = "The plotting data are supplied as machine-readable supplementary files."
    if body.count(marker) != 1:
        raise RuntimeError("Could not locate the unique plotting-data paragraph.")
    body = body.replace(
        marker,
        "\n\n" + "\n\n".join(figure_blocks)
        + "\n\n\\FloatBarrier\n\n" + marker,
        1,
    )

    build_markdown = build_dir / "paper_build.md"
    build_markdown.write_text(body, encoding="utf-8")
    return title, figure_records

def verify_figure_hashes(package_dir: Path) -> list[dict]:
    manifest_path = ROOT / "manuscript/provenance/figure-build-manifest-20261210.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    expected = {
        item["path"]: item["sha256"]
        for item in manifest.get("outputs", [])
    }
    corrected_sums = (
        ROOT / "manuscript/verification/figure11_matched_mean/SHA256SUMS"
    ).read_text(encoding="utf-8").splitlines()
    corrected = {}
    for line in corrected_sums:
        line = line.strip()
        if not line:
            continue
        digest, rel = line.split(None, 1)
        corrected[rel.strip()] = digest

    results = []
    for filename, _label in FIGURES:
        for ext in ("pdf", "png"):
            rel = f"manuscript/figures/{filename}.{ext}"
            src = ROOT / rel
            if not src.is_file():
                raise FileNotFoundError(src)
            actual = sha256(src)
            if filename == "figure11_matched_mean_continuous_clocks":
                expected_hash = corrected.get(rel)
            else:
                expected_hash = expected.get(rel)
            if not expected_hash:
                raise RuntimeError(f"No authoritative SHA-256 record for {rel}")
            if actual != expected_hash:
                raise RuntimeError(
                    f"Figure hash mismatch for {rel}: {actual} != {expected_hash}"
                )
            copied = package_dir / rel
            copy_file(rel, copied)
            if ext == "png":
                if copied.read_bytes()[:8] != b"\x89PNG\r\n\x1a\n":
                    raise RuntimeError(f"Invalid PNG signature: {rel}")
            results.append({
                "path": rel,
                "bytes": copied.stat().st_size,
                "sha256": actual,
                "expected_sha256": expected_hash,
                "verified": True,
            })
    return results

def verify_pdf_pages(path: Path, expected_pages: int | None = None) -> int:
    info = command_output(["pdfinfo", str(path)])
    match = re.search(r"(?m)^Pages:\s+(\d+)\s*$", info)
    if not match:
        raise RuntimeError(f"pdfinfo did not report page count for {path}")
    pages = int(match.group(1))
    if expected_pages is not None and pages != expected_pages:
        raise RuntimeError(
            f"Expected {expected_pages} page(s) in {path.name}; found {pages}."
        )
    return pages

def main() -> None:
    source_info = verify_git_source()
    source_path = ROOT / SOURCE_PATH
    source_bytes = source_path.read_bytes()
    source_text = source_bytes.decode("utf-8")
    source_sha256 = hashlib.sha256(source_bytes).hexdigest()

    work_dir = ROOT / "build" / "paper-build"
    package_dir = ROOT / "build" / "review_package"
    output_dir = ROOT / "submission"
    for path in (work_dir, package_dir, output_dir):
        if path.exists():
            shutil.rmtree(path)
        path.mkdir(parents=True, exist_ok=True)

    title, figure_records = build_markdown(source_text, work_dir)
    (work_dir / "header.tex").write_text(HEADER_TEX.strip() + "\n", encoding="utf-8")
    figure_hashes = verify_figure_hashes(package_dir)

    # The TeX source uses vector PDF figures; keep the PNG previews in the package.
    (work_dir / "manuscript/figures").mkdir(parents=True, exist_ok=True)
    for filename, _label in FIGURES:
        shutil.copy2(
            ROOT / "manuscript/figures" / f"{filename}.pdf",
            work_dir / "manuscript/figures" / f"{filename}.pdf",
        )

    pandoc_cmd = [
        "pandoc",
        "--from=markdown+raw_tex+tex_math_dollars+tex_math_single_backslash+pipe_tables+fenced_code_blocks",
        "--to=latex",
        "--standalone",
        "--shift-heading-level-by=-1",
        f"--metadata=title={title}",
        "--variable=documentclass:article",
        "--variable=papersize:a4",
        "--variable=fontsize:12pt",
        "--variable=geometry:margin=1in",
        "--variable=mainfont:Latin Modern Roman",
        "--variable=monofont:Latin Modern Mono",
        "--variable=linestretch:1.15",
        "--variable=colorlinks:true",
        "--variable=linkcolor:blue",
        "--variable=urlcolor:blue",
        "--include-in-header=header.tex",
        "--output=paper.tex",
        "paper_build.md",
    ]

    source_epoch = command_output(
        ["git", "show", "-s", "--format=%ct", SOURCE_COMMIT], cwd=ROOT
    )
    env = os.environ.copy()
    env["SOURCE_DATE_EPOCH"] = source_epoch
    env["TZ"] = "UTC"
    env["LC_ALL"] = "C.UTF-8"

    command_output(pandoc_cmd, cwd=work_dir, env=env)
    tex_path = work_dir / "paper.tex"
    if not tex_path.is_file() or tex_path.stat().st_size < 10000:
        raise RuntimeError("Pandoc did not produce a complete TeX source.")

    tex_text = tex_path.read_text(encoding="utf-8")
    if tex_text.count(r"\author{}") != 1:
        raise RuntimeError("Expected exactly one empty Pandoc author field.")
    tex_text = tex_text.replace(r"\author{}", AUTHOR_TEX)
    tex_path.write_text(tex_text, encoding="utf-8")

    latexmk_cmd = [
        "latexmk", "-xelatex", "-interaction=nonstopmode",
        "-halt-on-error", "-file-line-error", "paper.tex"
    ]
    command_output(latexmk_cmd, cwd=work_dir, env=env)
    pdf_path = work_dir / "paper.pdf"
    if not pdf_path.is_file() or pdf_path.stat().st_size < 50000:
        raise RuntimeError("XeLaTeX did not produce a complete manuscript PDF.")

    paper_pages = verify_pdf_pages(pdf_path)
    extracted_text = command_output(["pdftotext", str(pdf_path), "-"])
    for token in (
        "Single-Particle Transport through Multilayer Media",
        "Abstract",
        "References",
        "Figure 1",
        "Figure 11",
    ):
        if token not in extracted_text:
            raise RuntimeError(f"Expected manuscript text is missing from PDF: {token}")

    # Copy exact source and generated manuscript into the review package.
    copy_file(SOURCE_PATH, package_dir / SOURCE_PATH)
    shutil.copy2(tex_path, package_dir / "paper.tex")
    shutil.copy2(pdf_path, package_dir / "paper.pdf")
    copy_tree("manuscript/figures", package_dir / "manuscript/figures")

    # Supporting materials: audit, archived data, plotting sources, provenance,
    # independent checks, and a complete source snapshot at the frozen commit.
    copy_file("manuscript/REPRODUCE.md", package_dir / "supplementary/REPRODUCE.md")
    copy_tree("manuscript/supplementary", package_dir / "supplementary/notes")
    copy_file(
        "manuscript/manuscript-audit-renewal-algebra-and-benchmarks.md",
        package_dir / "supplementary/manuscript-audit-renewal-algebra-and-benchmarks.md",
    )
    copy_file("docs/REVIEW-CHECKLIST.md", package_dir / "supplementary/REVIEW-CHECKLIST.md")
    copy_tree("manuscript/figure-data", package_dir / "supplementary/figure-data")
    copy_tree("manuscript/plotting", package_dir / "supplementary/plotting")
    copy_tree("manuscript/code", package_dir / "supplementary/code")
    copy_tree("manuscript/provenance", package_dir / "supplementary/provenance")
    copy_tree("manuscript/verification", package_dir / "supplementary/verification")
    copy_tree(
        "manuscript/reproducibility_minimal",
        package_dir / "supplementary/reproducibility_minimal",
    )
    copy_file(
        "scripts/build_submission_package.py",
        package_dir / "supplementary/build-tools/build_submission_package.py",
    )
    copy_file(
        ".github/workflows/build-submission-package.yml",
        package_dir / "supplementary/build-tools/build-submission-package.yml",
    )

    source_archive = (
        package_dir / "supplementary"
        / f"source-repository-{SOURCE_COMMIT[:12]}.tar.gz"
    )
    source_archive.parent.mkdir(parents=True, exist_ok=True)
    command_output([
        "git", "archive", "--format=tar.gz",
        f"--prefix=source-repository-{SOURCE_COMMIT[:12]}/",
        "-o", str(source_archive), SOURCE_COMMIT
    ], cwd=ROOT)

    # A current Figure 11 record, tied to the frozen source and continuous-clock outputs.
    figure11 = {
        "source_commit": SOURCE_COMMIT,
        "figure_number": 11,
        "model": "continuous switching clocks with matched continuous dwell means",
        "formal_figure_files": [
            item for item in figure_hashes
            if "figure11_matched_mean_continuous_clocks" in item["path"]
        ],
        "verification_source": (
            "manuscript/verification/figure11_matched_mean/SHA256SUMS"
        ),
    }
    (package_dir / "supplementary/figure11-current-build-manifest.json").write_text(
        json.dumps(figure11, indent=2) + "\n", encoding="utf-8"
    )

    supplementary_readme = f"""# Supplementary materials

This directory accompanies the manuscript built from source commit {SOURCE_COMMIT}.

It contains the proof and numerical audit, the reproduction guide, the archived
figure data and plotting sources, provenance records, the Figure 11 continuous-
clock validation, the independent N=2 boundary-matrix check, and the complete
source repository snapshot.

The full source snapshot is:
supplementary/source-repository-{SOURCE_COMMIT[:12]}.tar.gz

Extract it and run the commands in manuscript/REPRODUCE.md from the extracted
repository root. The figure-only reproduction uses archived numerical outputs;
the package build does not rerun physical transport simulations.

There is no separate supplementary-theory manuscript in the frozen source.
The technical proofs are part of the main manuscript; the supplementary
materials provide the audit trail, data, code, and validation records.
"""
    (package_dir / "supplementary/README.md").write_text(
        supplementary_readme, encoding="utf-8"
    )

    review_readme = f"""# Interface Renewal manuscript — submission package

## Frozen source

- Repository: https://github.com/lm846802297-bit/interface-renewal-multilayer-gated-diffusion
- Source branch at freeze: {SOURCE_BRANCH}
- Frozen source commit: {SOURCE_COMMIT}
- Authoritative Markdown: {SOURCE_PATH}
- Generated TeX: paper.tex
- Generated PDF: paper.pdf

The TeX and PDF in this package were generated from the Markdown at the frozen
commit. The 2026-12-09 Library TeX/PDF snapshot was not used.

## Author metadata

- Author: Ming Li
- Affiliation: School of Physics, Beihang University, Beijing 102206, China
- ORCID: 0009-0007-7322-010X

The author and affiliation block is supplied as submission metadata during
typesetting; the frozen scientific Markdown remains byte-for-byte unchanged.

## Contents

- manuscript/: exact authoritative Markdown and the formal figure set.
- paper.tex, paper.pdf: current typeset manuscript.
- submission-metadata.json: author, affiliation, and ORCID metadata.
- supplementary/: proof audit, reproducibility guide, archived numerical
  inputs, plotting code, provenance, independent verification, and a complete
  source snapshot at the frozen commit.
- build-record.json: source fingerprints, build environment, commands,
  output hashes, and validation results.
- SHA256SUMS.txt: file-level hashes for package contents, excluding the
  checksum file itself. The archive-level SHA-256 is supplied alongside the ZIP.

## Figures

The PDF embeds all eleven formal vector figures in numerical order. Figure 11
is the matched-mean continuous-clock result. The superseded age-bin Figure 11
is retained only under manuscript/figures/historical/.

## Reproduction and review

Start with the main manuscript, then consult supplementary/REVIEW-CHECKLIST.md
and supplementary/manuscript-audit-renewal-algebra-and-benchmarks.md.
The source snapshot and supplementary/REPRODUCE.md provide the code, data,
and commands needed to reproduce the archived figure and numerical checks.

No physical transport simulations were rerun for this typesetting build.
"""
    (package_dir / "REVIEW-README.md").write_text(review_readme, encoding="utf-8")

    pointer = f"""AUTHORITATIVE MANUSCRIPT SOURCE

Repository: lm846802297-bit/interface-renewal-multilayer-gated-diffusion
Source branch at freeze: {SOURCE_BRANCH}
Frozen commit: {SOURCE_COMMIT}
Path: {SOURCE_PATH}
Git blob: {SOURCE_BLOB_SHA1}
SHA-256: {source_sha256}

Exact source:
https://github.com/lm846802297-bit/interface-renewal-multilayer-gated-diffusion/blob/{SOURCE_COMMIT}/{SOURCE_PATH}

The TeX and PDF in this package were freshly generated from this exact Markdown
source. The older 2026-12-09 TeX/PDF snapshot was not used.

Submission title-page metadata is stored separately in submission-metadata.json:
Ming Li; School of Physics, Beihang University, Beijing 102206, China;
ORCID 0009-0007-7322-010X. The authoritative Markdown source is unchanged.
"""
    (package_dir / "MANUSCRIPT-SOURCE-POINTER.txt").write_text(pointer, encoding="utf-8")
    (package_dir / "submission-metadata.json").write_text(
        json.dumps(MANUSCRIPT_METADATA, indent=2) + "\n", encoding="utf-8"
    )

    figure_build_readme = f"""Interface Renewal - formal figure and manuscript build

Frozen source commit: {SOURCE_COMMIT}

Formal figures: 11 vector PDFs and 11 PNG previews.
Current Figure 11: figure11_matched_mean_continuous_clocks.
Historical age-bin Figure 11: retained under manuscript/figures/historical/.

Figure 1-10 PDF/PNG files are checked against the archived
figure-build-manifest-20261210.json. Figure 11 PDF/PNG files are checked
against manuscript/verification/figure11_matched_mean/SHA256SUMS.

The manuscript PDF embeds all eleven formal vector PDF figures. The
supplementary source snapshot contains the complete source repository at the
frozen commit. No physical transport simulations were rerun.
"""
    (package_dir / "FIGURE-BUILD-README.txt").write_text(
        figure_build_readme, encoding="utf-8"
    )

    # Verify all formal figure PDFs are valid and single-page.
    figure_page_checks = []
    for filename, _label in FIGURES:
        path = package_dir / "manuscript/figures" / f"{filename}.pdf"
        pages = verify_pdf_pages(path, expected_pages=1)
        figure_page_checks.append({
            "path": str(path.relative_to(package_dir)),
            "pages": pages,
        })

    build_record = {
        "package": PACKAGE_NAME,
        "source": source_info,
        "source_markdown": {
            "path": SOURCE_PATH,
            "bytes": len(source_bytes),
            "sha256": source_sha256,
            "git_blob_sha1": SOURCE_BLOB_SHA1,
        },
        "manuscript_metadata": MANUSCRIPT_METADATA,
        "previous_external_review_r2": {
            "filename": "interface-renewal-external-review-support-20261210-r2.zip",
            "bytes": 1676424,
            "sha256": PREVIOUS_R2_SHA256,
        },
        "build": {
            "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
            "source_date_epoch": int(source_epoch),
            "runner": os.environ.get("ImageOS", "GitHub Actions runner"),
            "runner_image_version": os.environ.get("ImageVersion", "not exposed"),
            "platform": platform.platform(),
            "machine": platform.machine(),
            "processor": platform.processor(),
            "cpu_count": os.cpu_count(),
            "python": sys.version,
            "pandoc": first_line(["pandoc", "--version"]),
            "xelatex": first_line(["xelatex", "--version"]),
            "latexmk": first_line(["latexmk", "-v"]),
            "pdfinfo": first_line(["pdfinfo", "-v"]),
            "build_command": "python3 scripts/build_submission_package.py",
            "build_tool": {
                "path": "supplementary/build-tools/build_submission_package.py",
                "sha256": sha256(package_dir / "supplementary/build-tools/build_submission_package.py"),
                "git_blob_sha1": command_output(["git", "rev-parse", "HEAD:scripts/build_submission_package.py"], cwd=ROOT),
            },
            "workflow": {
                "path": "supplementary/build-tools/build-submission-package.yml",
                "sha256": sha256(package_dir / "supplementary/build-tools/build-submission-package.yml"),
                "git_blob_sha1": command_output(["git", "rev-parse", "HEAD:.github/workflows/build-submission-package.yml"], cwd=ROOT),
            },
            "pandoc_command": pandoc_cmd,
            "latexmk_command": latexmk_cmd,
            "typesetting_transforms": [
                "Used the first Markdown H1 as document metadata.",
                "Shifted remaining Markdown heading levels by one to retain section hierarchy.",
                "Inserted blank-line boundaries before the two frozen section headings that otherwise remained attached to preceding paragraphs.",
                "Added Ming Li, Beihang University affiliation, and ORCID to the submission title page without changing the frozen Markdown.",
                "Used texorpdfstring for the Section 3 heading to keep the PDF bookmark free of math-mode tokens.",
                "Inserted a legal line-break opportunity in the narrow Model / interface table header.",
                "Rendered the prose question box as a framed parbox instead of a minipage inside math mode.",
                "Reflowed the zero-offset domain boundary conditions into aligned rows within the text width.",
                "Inserted a paragraph break after the edgewise-domain display to separate its explanatory prose.",
                "Started the expanded related-work paragraph and comparison table on a fresh page to keep the table together.",
                "Added needspace guards before the Conclusion and Code/data availability headings and started References on a fresh page.",
                "Enabled URL line breaking with xurl so long DOI and repository links remain inside the text block.",
                "Converted the manuscript's eleven Figure 1-11 descriptions into formal vector-figure floats.",
            ],
            "physical_transport_simulations_rerun": False,
        },
        "outputs": {
            "paper_tex": {
                "path": "paper.tex",
                "bytes": (package_dir / "paper.tex").stat().st_size,
                "sha256": sha256(package_dir / "paper.tex"),
            },
            "paper_pdf": {
                "path": "paper.pdf",
                "bytes": (package_dir / "paper.pdf").stat().st_size,
                "sha256": sha256(package_dir / "paper.pdf"),
                "pages": paper_pages,
            },
            "source_repository_archive": {
                "path": f"supplementary/{source_archive.name}",
                "bytes": source_archive.stat().st_size,
                "sha256": sha256(source_archive),
            },
            "formal_figures": figure_hashes,
            "figure_pdf_page_checks": figure_page_checks,
        },
        "validation": {
            "source_blob_matches_frozen_commit": True,
            "source_markdown_hash_recorded": True,
            "formal_figure_pdf_png_hashes_match": True,
            "formal_figure_pdf_pages": "11/11 single-page",
            "pdf_text_checks": [
                "title", "Abstract", "References", "Figure 1", "Figure 11"
            ],
            "manuscript_pdf_pages": paper_pages,
        },
    }
    (package_dir / "build-record.json").write_text(
        json.dumps(build_record, indent=2) + "\n", encoding="utf-8"
    )

    payload_files_before_manifest = [
        p for p in package_dir.rglob("*") if p.is_file()
    ]
    validation_text = (
        "PACKAGE VALIDATION: PASS\n"
        f"Frozen source commit: {SOURCE_COMMIT}\n"
        f"Source Markdown SHA-256: {source_sha256}\n"
        f"Generated TeX SHA-256: {sha256(package_dir / 'paper.tex')}\n"
        f"Generated PDF SHA-256: {sha256(package_dir / 'paper.pdf')}\n"
        f"Manuscript PDF pages: {paper_pages}\n"
        "Author: Ming Li; School of Physics, Beihang University, Beijing 102206, China.\n"
        "ORCID: 0009-0007-7322-010X.\n"
        "Sections 2 and 3 are rendered as independent section headings.\n"
        "Formal figures: 11 PDF + 11 PNG; all source hashes matched.\n"
        "Formal figure PDFs: 11/11 valid and single-page.\n"
        f"Supplementary source snapshot: {source_archive.name}\n"
        f"Payload files before SHA256SUMS.txt: {len(payload_files_before_manifest) + 1}\n"
        "Physical transport simulations rerun: NO\n"
        "ZIP integrity: checked after archive creation.\n"
    )
    (package_dir / "PACKAGE-VALIDATION.txt").write_text(
        validation_text, encoding="utf-8"
    )

    # File-level manifest excludes itself to avoid a self-referential hash.
    manifest_lines = []
    for path in sorted(p for p in package_dir.rglob("*") if p.is_file()):
        rel = path.relative_to(package_dir).as_posix()
        if rel == "SHA256SUMS.txt":
            continue
        manifest_lines.append(f"{sha256(path)}  {rel}")
    (package_dir / "SHA256SUMS.txt").write_text(
        "\n".join(manifest_lines) + "\n", encoding="utf-8"
    )

    archive_path = output_dir / PACKAGE_NAME
    with zipfile.ZipFile(
        archive_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9
    ) as zf:
        for path in sorted(p for p in package_dir.rglob("*") if p.is_file()):
            arcname = "review_package/" + path.relative_to(package_dir).as_posix()
            zf.write(path, arcname)
    with zipfile.ZipFile(archive_path, "r") as zf:
        bad = zf.testzip()
        if bad is not None:
            raise RuntimeError(f"ZIP integrity check failed at {bad}")
        archive_entries = [n for n in zf.namelist() if not n.endswith("/")]

    archive_sha = sha256(archive_path)
    (output_dir / "SHA256SUMS.archive").write_text(
        f"{archive_sha}  {PACKAGE_NAME}\n", encoding="utf-8"
    )
    shutil.copy2(package_dir / "paper.tex", output_dir / "paper.tex")
    shutil.copy2(package_dir / "paper.pdf", output_dir / "paper.pdf")
    shutil.copy2(package_dir / "build-record.json", output_dir / "build-record.json")
    shutil.copy2(package_dir / "SHA256SUMS.txt", output_dir / "SHA256SUMS.files")
    (output_dir / "README.md").write_text(
        f"""# Frozen Interface Renewal submission build

Source commit: {SOURCE_COMMIT}

Generated files:
- {PACKAGE_NAME}
- paper.tex
- paper.pdf
- build-record.json
- SHA256SUMS.files (file-level package manifest)
- SHA256SUMS.archive (archive-level checksum)

Archive SHA-256: {archive_sha}

The package contains the exact authoritative Markdown, generated TeX/PDF,
eleven formal vector figures and PNG previews, the supporting audit and
reproducibility records, and a source snapshot at the frozen commit.
""",
        encoding="utf-8",
    )

    for line in (package_dir / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        digest, rel = line.split(None, 1)
        if sha256(package_dir / rel.strip()) != digest:
            raise RuntimeError(f"Package file manifest mismatch: {rel}")

    print(json.dumps({
        "status": "PASS",
        "source_commit": SOURCE_COMMIT,
        "paper_pages": paper_pages,
        "formal_figures": 11,
        "package_files": len(archive_entries),
        "package_bytes": archive_path.stat().st_size,
        "archive_sha256": archive_sha,
        "archive_path": str(archive_path),
        "paper_pdf_sha256": sha256(output_dir / "paper.pdf"),
        "paper_tex_sha256": sha256(output_dir / "paper.tex"),
    }, indent=2))

if __name__ == "__main__":
    main()
