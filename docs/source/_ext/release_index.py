"""Sphinx extension: a compact, searchable index of the release notes.

``.. release-index::`` reads every ``release_notes/v*.rst`` at build time
and renders the latest release as a featured card followed by a
scrollable, filterable list of the earlier ones (version, date, change
badges and a one-sentence summary). New release notes appear without
editing the index page. Dates come from the note's ``*Released ...*``
line or, failing that, from the matching entry of ``changelog.rst``.
"""

from __future__ import annotations

import html
import re
from pathlib import Path

from docutils import nodes
from docutils.parsers.rst import Directive

_BADGES = ("Feature", "Enhancement", "Fix", "Breaking", "API Change",
           "Docs", "Build", "Tests", "Performance", "Deprecation")
_VERSION_FILE = re.compile(r"^v(\d+)\.(\d+)\.(\d+)\.rst$")


def _plain(text: str) -> str:
    """Strip the reST markup used in release-note prose."""
    text = re.sub(r"`([^`<]+?)\s*<[^>]+>`__?", r"\1", text)
    # Roles: modules keep their dotted path, objects their last name
    # (as Sphinx shows ``~`` references).
    text = re.sub(
        r":([a-z:]+):`~?([^`<]+?)(?:\s*<[^>]+>)?`",
        lambda m: (m.group(2) if m.group(1).endswith("mod")
                   else m.group(2).split(".")[-1]),
        text,
    )
    text = re.sub(r"``([^`]+)``", r"\1", text)
    text = re.sub(r"\|([A-Za-z ]+)\|", "", text)
    text = text.replace("\\ ", "").replace("*", "")
    return " ".join(text.split())


def _first_sentence(paragraph: str, limit: int = 220) -> str:
    """Leading sentences of *paragraph*: at least ~80 characters, so a
    terse opener such as "A patch release." is followed by its detail."""
    text = _plain(paragraph)
    sentences = re.findall(r".+?[.;](?=\s|$)", text) or [text]
    summary = ""
    for sentence in sentences:
        summary = (summary + " " + sentence.strip()).strip()
        if len(summary) >= 80:
            break
    if len(summary) > limit:
        summary = summary[: limit - 1].rsplit(" ", 1)[0] + "…"
    return summary


def _changelog_dates(srcdir: Path) -> dict:
    path = srcdir / "changelog.rst"
    if not path.exists():
        return {}
    text = path.read_text(encoding="utf-8")
    pattern = (r"\*\*(\d+\.\d+\.\d+)\*\*\s+—\s+"
               r"\*(\d{4}-\d{2}-\d{2})\*")
    return dict(re.findall(pattern, text))


def _parse(path: Path, dates: dict) -> dict:
    text = path.read_text(encoding="utf-8")
    version = ".".join(_VERSION_FILE.match(path.name).groups())
    lines = text.splitlines()
    badges = []
    status = ""
    date = ""
    m = re.search(r"\*Released (\d{4}-\d{2}-\d{2})", text)
    if m:
        date = m.group(1)
    m = re.search(r"^\*\((.+?)\)\*\s*$", text, flags=re.M)
    if m:
        status = m.group(1)
    for line in lines:
        if line.startswith(f"pyCSAMT {version}") or line.startswith(
            f"pyCSAMT v{version}"
        ):
            badges = [b for b in _BADGES if f"|{b}|" in line]
            break
    # First prose paragraph after the release heading underline: split
    # into paragraphs and skip the "*Released ...*" / "*(status)*" ones,
    # which may run over several lines.
    paragraph = []
    m = re.search(r"^~{6,}\s*$", text, flags=re.M)
    body = text[m.end():] if m else text
    for block in re.split(r"\n\s*\n", body):
        lines_ = [ln.strip() for ln in block.strip().splitlines()]
        if not lines_ or lines_[0].startswith(("*", "..", ":")):
            continue
        paragraph = lines_
        break
    return {
        "version": version,
        "date": date or dates.get(version, ""),
        "status": status,
        "badges": badges,
        "summary": _first_sentence(" ".join(paragraph)) if paragraph else "",
        "docname": f"release_notes/{path.stem}",
        "key": tuple(int(x) for x in version.split(".")),
    }


def _badge_html(badges) -> str:
    return "".join(
        f'<span class="pyc-rn-badge pyc-rn-{b.lower().replace(" ", "-")}">'
        f"{html.escape(b)}</span>"
        for b in badges
    )


class ReleaseIndex(Directive):
    has_content = False

    def run(self):
        env = self.state.document.settings.env
        builder = env.app.builder
        srcdir = Path(env.srcdir)
        folder = srcdir / "release_notes"
        dates = _changelog_dates(srcdir)
        releases = []
        for path in folder.glob("v*.rst"):
            if _VERSION_FILE.match(path.name):
                env.note_dependency(str(path))
                releases.append(_parse(path, dates))
        env.note_dependency(str(srcdir / "changelog.rst"))
        releases.sort(key=lambda r: r["key"], reverse=True)
        if not releases:
            return []

        def uri(r):
            return builder.get_relative_uri(env.docname, r["docname"])

        latest, rest = releases[0], releases[1:]
        parts = [
            '<div class="pyc-rn">',
            f'<a class="pyc-rn-featured" href="{uri(latest)}">',
            '<span class="pyc-rn-kicker">Latest release</span>',
            f'<span class="pyc-rn-featured-version">'
            f'pyCSAMT {html.escape(latest["version"])}</span>',
            f'<span class="pyc-rn-date">{html.escape(latest["date"])}</span>',
            f'<span class="pyc-rn-badges">{_badge_html(latest["badges"])}'
            "</span>",
            f'<span class="pyc-rn-summary">'
            f'{html.escape(latest["summary"])}</span>',
            '<span class="pyc-rn-more">Read the release notes →</span>',
            "</a>",
            '<div class="pyc-rn-tools">',
            '<input type="search" class="pyc-rn-filter" '
            'placeholder="Filter by version or keyword…" '
            'aria-label="Filter release notes">',
            f'<span class="pyc-rn-count">{len(rest)} earlier releases</span>',
            "</div>",
            '<ol class="pyc-rn-list" tabindex="0" '
            'aria-label="Earlier releases">',
        ]
        for r in rest:
            note = (f'<span class="pyc-rn-status">{html.escape(r["status"])}'
                    "</span>" if r["status"] else "")
            search = " ".join([r["version"], r["summary"], r["status"],
                               *r["badges"]]).lower()
            parts += [
                f'<li data-search="{html.escape(search)}">',
                f'<a class="pyc-rn-item" href="{uri(r)}">',
                f'<span class="pyc-rn-version">{html.escape(r["version"])}'
                "</span>",
                f'<span class="pyc-rn-date">{html.escape(r["date"])}</span>',
                f'<span class="pyc-rn-badges">{_badge_html(r["badges"])}'
                f"{note}</span>",
                f'<span class="pyc-rn-summary">{html.escape(r["summary"])}'
                "</span>",
                "</a></li>",
            ]
        parts += [
            "</ol>",
            '<p class="pyc-rn-empty" hidden>No release matches the filter.'
            "</p>",
            "</div>",
        ]
        return [nodes.raw("", "\n".join(parts), format="html")]


def setup(app):
    app.add_directive("release-index", ReleaseIndex)
    app.add_css_file("css/release-index.css")
    app.add_js_file("js/release-index.js", defer="defer")
    return {"version": "1.0", "parallel_read_safe": True,
            "parallel_write_safe": True}
