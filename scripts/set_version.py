#!/usr/bin/env python3
"""Write a release version and its date into every file that repeats them.

    python3 scripts/set_version.py X.Y.Z [YYYY-MM-DD]

Without arguments, check that the files and the newest section of
CHANGELOG.md state one version and one date.
"""

import datetime
import re
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]

# Each pattern matches one line of its file. The group is the value.
VERSION = r"(\d+\.\d+\.\d+)"
VERSION_LINES = [
    ("meson.build", rf"^  version: '{VERSION}',$"),
    ("pixi.toml", rf'^version = "{VERSION}"$'),
    ("Doxyfile", rf"^PROJECT_NUMBER         = {VERSION}$"),
    ("CITATION.cff", rf"^version: {VERSION}$"),
    ("codemeta.json", rf'^  "version": "{VERSION}",$'),
    ("codemeta.json", rf'^  "softwareVersion": "{VERSION}",$'),
    (".zenodo.json", rf'^  "version": "{VERSION}",$'),
]
DATE = r"(\d{4}-\d{2}-\d{2})"
DATE_LINES = [
    ("CITATION.cff", rf'^date-released: "{DATE}"$'),
    ("codemeta.json", rf'^  "datePublished": "{DATE}",$'),
    (".zenodo.json", rf'^  "publication_date": "{DATE}",$'),
]


def find(name, pattern):
    """Return the text of a file and the only match of the pattern in it."""
    text = (ROOT / name).read_text(encoding="utf-8")
    matches = list(re.finditer(pattern, text, re.MULTILINE))
    if len(matches) != 1:
        raise SystemExit(f"{name}: {len(matches)} lines match {pattern}")
    return text, matches[0]


def write(lines, value):
    for name, pattern in lines:
        text, match = find(name, pattern)
        start, end = match.span(1)
        (ROOT / name).write_text(
            text[:start] + value + text[end:], encoding="utf-8"
        )


def check():
    text = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    newest = re.search(rf"^## {VERSION} \({DATE}\)$", text, re.MULTILINE)
    failures = [
        f"{name}: {find(name, pattern)[1].group()}"
        for lines, value in zip((VERSION_LINES, DATE_LINES), newest.groups())
        for name, pattern in lines
        if find(name, pattern)[1].group(1) != value
    ]
    if failures:
        raise SystemExit(
            "CHANGELOG.md states version {} of {}, but\n".format(*newest.groups())
            + "\n".join(failures)
        )


def main(arguments):
    if not arguments:
        check()
        return
    version = arguments[0]
    date = (arguments[1:] or [datetime.date.today().isoformat()])[0]
    if not re.fullmatch(VERSION, version) or not re.fullmatch(DATE, date):
        raise SystemExit(__doc__)
    write(VERSION_LINES, version)
    write(DATE_LINES, date)


if __name__ == "__main__":
    main(sys.argv[1:])
