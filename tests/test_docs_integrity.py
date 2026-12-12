"""Automated documentation, LaTeX, and notebook integrity tests (pure stdlib)."""
from __future__ import annotations

import ast
import json
from pathlib import Path
import re
import unittest
from urllib.parse import unquote


REPO_ROOT = Path(__file__).resolve().parents[1]
LEGACY_DOC = "docs/11-manual-correcciones-v0.1.md"

# Unicode Greek/Coptic (0370-03FF), superscripts/subscripts (2070-209F),
# arrows/math operators/misc math symbols (2190-22FF, 27C0-27EF, 2980-29FF, 2A00-2AFF).
UNICODE_MATH_RE = re.compile(
    r"[\u0370-\u03FF\u2070-\u209F\u2190-\u22FF\u27C0-\u27EF\u2980-\u29FF\u2A00-\u2AFF]"
)
FENCE_RE = re.compile(r"^(`{3,}|~{3,})")
INLINE_CODE_RE = re.compile(r"`+[^`\n]*?`+")
LINK_RE = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")
HTML_ANCHOR_RE = re.compile(
    r"<a\s+[^>]*(?:id|name)\s*=\s*['\"]([^'\"]+)['\"]",
    re.IGNORECASE,
)
LATEX_DELIM_RE = re.compile(r"\\\(|\\\)|\\\[|\\\]")
MATH_SPAN_RE = re.compile(
    r"(?<!\\)\$\$(.+?)(?<!\\)\$\$|(?<!\\)\$([^$\n]+?)(?<!\\)\$",
    re.DOTALL,
)


def _all_markdown_files() -> list[Path]:
    return sorted(p for p in REPO_ROOT.rglob("*.md") if ".git" not in p.parts)


def _non_archive_markdown_files() -> list[Path]:
    return [p for p in _all_markdown_files() if "archive" not in p.parts]


def _non_legacy_markdown_files() -> list[Path]:
    return [
        p
        for p in _non_archive_markdown_files()
        if p.relative_to(REPO_ROOT).as_posix() != LEGACY_DOC
    ]


def _strip_fenced_and_inline_code(text: str) -> list[tuple[int, str]]:
    """Return (1-based line_no, cleaned_line) excluding fenced code blocks and inline code."""
    out: list[tuple[int, str]] = []
    in_fence = False
    fence_char = ""
    fence_len = 0
    for idx, line in enumerate(text.splitlines(), 1):
        stripped = line.lstrip()
        m = FENCE_RE.match(stripped)
        if m:
            if not in_fence:
                in_fence = True
                fence_char = m.group(1)[0]
                fence_len = len(m.group(1))
                continue
            if stripped.startswith(fence_char * fence_len) and stripped[fence_len:].strip() == "":
                in_fence = False
                continue
        if in_fence:
            continue
        out.append((idx, INLINE_CODE_RE.sub("", line)))
    return out


def _gfm_slug(heading: str) -> str:
    """Approximate GitHub Flavored Markdown heading slugification."""
    s = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", heading)
    s = re.sub(r"[`*_~]", "", s)
    s = s.strip().lower()
    chars: list[str] = []
    for ch in s:
        if ch.isalnum() or ch in ("-", "_"):
            chars.append(ch)
        elif ch.isspace():
            chars.append("-")
    return "".join(chars)


def _collect_anchors(path: Path) -> set[str]:
    anchors: set[str] = set()
    counts: dict[str, int] = {}
    in_fence = False
    fence_char = ""
    fence_len = 0
    for line in path.read_text(encoding="utf-8").splitlines():
        stripped = line.lstrip()
        m = FENCE_RE.match(stripped)
        if m:
            if not in_fence:
                in_fence = True
                fence_char = m.group(1)[0]
                fence_len = len(m.group(1))
                continue
            if stripped.startswith(fence_char * fence_len) and stripped[fence_len:].strip() == "":
                in_fence = False
                continue
        if in_fence:
            continue
        hm = re.match(r"^#{1,6}\s+(.+?)\s*#*\s*$", line)
        if hm:
            slug = _gfm_slug(hm.group(1))
            if slug:
                count = counts.get(slug, 0)
                counts[slug] = count + 1
                anchors.add(slug if count == 0 else f"{slug}-{count}")
        for am in HTML_ANCHOR_RE.finditer(line):
            anchors.add(am.group(1))
    return anchors


class TestDocsIntegrity(unittest.TestCase):
    """Repository-wide documentation, LaTeX, link, and notebook integrity checks."""

    def test_no_empty_markdown_files(self) -> None:
        empty = [
            p.relative_to(REPO_ROOT).as_posix()
            for p in _all_markdown_files()
            if p.stat().st_size == 0
        ]
        self.assertEqual(empty, [], f"Found empty markdown files: {empty}")

    def test_readme_references_all_docs_and_research_readmes(self) -> None:
        readme_text = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
        expected = sorted(
            [p.relative_to(REPO_ROOT).as_posix() for p in (REPO_ROOT / "docs").rglob("*.md")]
            + [
                p.relative_to(REPO_ROOT).as_posix()
                for p in (REPO_ROOT / "research").rglob("README.md")
            ]
        )
        missing = [rel for rel in expected if rel not in readme_text]
        self.assertEqual(
            missing,
            [],
            f"Documentation files missing from README.md: {missing}",
        )

    def test_no_broken_relative_links_or_anchors(self) -> None:
        anchor_cache: dict[Path, set[str]] = {}

        def get_anchors(path: Path) -> set[str]:
            resolved = path.resolve()
            if resolved not in anchor_cache:
                anchor_cache[resolved] = _collect_anchors(resolved)
            return anchor_cache[resolved]

        broken: list[str] = []
        for md_path in _non_archive_markdown_files():
            rel_md = md_path.relative_to(REPO_ROOT).as_posix()
            is_legacy = rel_md == LEGACY_DOC
            for line_no, line in _strip_fenced_and_inline_code(md_path.read_text(encoding="utf-8")):
                for lm in LINK_RE.finditer(line):
                    raw = lm.group(1).strip()
                    target = raw.split()[0] if " " in raw and not raw.startswith("<") else raw
                    target = target.strip("<>")
                    if re.match(r"^(https?:|mailto:|tel:|data:)", target, re.IGNORECASE):
                        continue
                    if target.startswith("#"):
                        if is_legacy:
                            continue
                        frag = unquote(target[1:])
                        if frag not in get_anchors(md_path):
                            broken.append(f"{rel_md}:{line_no} -> #{frag}")
                        continue
                    path_part, _, frag = target.partition("#")
                    path_part = unquote(path_part)
                    resolved = (md_path.parent / path_part).resolve()
                    if Path(path_part).is_absolute() or not resolved.is_relative_to(REPO_ROOT):
                        broken.append(f"{rel_md}:{line_no} -> use a repository-relative path")
                    elif not resolved.exists():
                        broken.append(f"{rel_md}:{line_no} -> {target}")
                    elif (
                        frag
                        and not is_legacy
                        and resolved.is_file()
                        and resolved.suffix.lower() == ".md"
                        and unquote(frag) not in get_anchors(resolved)
                    ):
                        broken.append(f"{rel_md}:{line_no} -> {target}")

        self.assertEqual(broken, [], f"Broken relative links/anchors: {broken}")

    def test_no_paren_or_bracket_latex_delimiters(self) -> None:
        violations: list[str] = []
        for md_path in _non_legacy_markdown_files():
            rel_md = md_path.relative_to(REPO_ROOT).as_posix()
            for line_no, line in _strip_fenced_and_inline_code(md_path.read_text(encoding="utf-8")):
                if LATEX_DELIM_RE.search(line):
                    violations.append(f"{rel_md}:{line_no}: {line.strip()[:80]}")
        self.assertEqual(
            violations,
            [],
            f"Found \\(...\\) or \\[...\\] LaTeX delimiters: {violations}",
        )

    def test_no_unicode_greek_or_math_inside_latex_spans(self) -> None:
        violations: list[str] = []
        for md_path in _non_legacy_markdown_files():
            rel_md = md_path.relative_to(REPO_ROOT).as_posix()
            cleaned = "\n".join(
                line
                for _, line in _strip_fenced_and_inline_code(md_path.read_text(encoding="utf-8"))
            )
            for match in MATH_SPAN_RE.finditer(cleaned):
                expr = match.group(1) if match.group(1) is not None else match.group(2)
                bad = UNICODE_MATH_RE.findall(expr)
                if bad:
                    violations.append(f"{rel_md}: {bad} in {expr[:60]!r}")
        self.assertEqual(
            violations,
            [],
            f"Found Unicode Greek/math characters inside $...$/$$...$$: {violations}",
        )

    def test_no_underscore_star_outside_code_and_math(self) -> None:
        violations: list[str] = []
        for md_path in _non_legacy_markdown_files():
            rel_md = md_path.relative_to(REPO_ROOT).as_posix()
            cleaned_lines = _strip_fenced_and_inline_code(md_path.read_text(encoding="utf-8"))
            joined = "\n".join(f"{ln}\t{txt}" for ln, txt in cleaned_lines)
            # Strip $...$ and $$...$$ math spans so valid LaTeX like E_* is not flagged.
            no_math = MATH_SPAN_RE.sub("", joined)
            for row in no_math.splitlines():
                line_no, _, txt = row.partition("\t")
                if "_*" in txt:
                    violations.append(f"{rel_md}:{line_no}: {txt.strip()[:80]}")
        self.assertEqual(
            violations,
            [],
            f"Found '_*' outside code and math spans: {violations}",
        )

    def test_notebooks_valid_nbformat_v4_and_python_syntax(self) -> None:
        notebooks = sorted((REPO_ROOT / "notebooks").glob("*.ipynb"))
        self.assertTrue(notebooks, "Expected at least one notebook in notebooks/")
        for nb_path in notebooks:
            rel_nb = nb_path.relative_to(REPO_ROOT).as_posix()
            with self.subTest(notebook=rel_nb):
                data = json.loads(nb_path.read_text(encoding="utf-8"))
                self.assertEqual(data.get("nbformat"), 4, f"{rel_nb}: expected nbformat == 4")
                self.assertIsInstance(data.get("nbformat_minor"), int)
                self.assertIsInstance(data.get("metadata"), dict)
                cells = data.get("cells")
                self.assertIsInstance(cells, list)
                for idx, cell in enumerate(cells):
                    self.assertIn(cell.get("cell_type"), ("markdown", "code", "raw"))
                    source = cell.get("source", [])
                    code_text = "".join(source) if isinstance(source, list) else str(source)
                    if cell.get("cell_type") == "code":
                        # Strip Jupyter line magics/shell escapes only if present; otherwise parse directly.
                        ast.parse(code_text, filename=f"{rel_nb}#cell[{idx}]")


if __name__ == "__main__":
    unittest.main()
