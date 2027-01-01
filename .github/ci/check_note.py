"""Validate one informational R CMD check NOTE against its full log."""

import re
import sys
from pathlib import Path


def matches_note(lines, expected):
    issues = [i for i, line in enumerate(lines)
              if line.startswith("*") and line.endswith((" NOTE", " WARNING", " ERROR"))]
    if len(issues) != 1 or lines[-2:] != ["* DONE", "Status: 1 NOTE"]:
        return False
    start = issues[0]
    end = start + len(expected)
    return (end < len(lines) and lines[end].startswith("* ")
            and lines[start:end] == expected)


def source_size_note(lines, verified_bytes, *, windows=False):
    if not re.fullmatch(r"[1-9][0-9]{6,15}", verified_bytes) or int(verified_bytes) <= 5_000_000:
        return False
    template = Path(__file__).with_name("source-size-note.txt").read_text(encoding="utf-8")
    if windows:
        template = template.replace("‘", "'").replace("’", "'")
    return matches_note(lines, template.replace("{bytes}", verified_bytes).splitlines())


if __name__ == "__main__":
    log, size = sys.argv[1:]
    text = Path(log).read_text(encoding="utf-8")
    if not text.endswith("* DONE\nStatus: OK\n"):
        if not source_size_note(text.splitlines(), size):
            sys.exit(1)
        print(f"Retained source tarball size NOTE ({size} bytes).")
