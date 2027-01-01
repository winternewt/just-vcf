"""Fold the landed changelog fragments into docs/CHANGELOG.md, so branches never edit it.

Every branch used to add its entry at the top of `## Unreleased`, which is one line for all of them:
of the 156 merges in the three weeks to 2027-01-01, 79 had both sides editing that file, and each was
a conflict resolved by hand with an entry to lose. A branch now writes its entry as a file of its own
under `docs/changelog.d/`, named for the item it belongs to (`RM412.md`, or a short upper-case slug
where no item owns it). Two branches cannot collide on distinct file names, and a merge has nothing to
resolve.

The lead folds them on `main` after a landing, in a commit of its own:

    uv run python scripts/changelog_fold.py fold

`fold` reads every fragment, checks it, inserts the lot at the top of `## Unreleased` in file-name
order, and `git rm`s the fragments it consumed. Order within one fold is by name and not by time: a
fold usually carries one landing's entry, and the changelog's "newest first" is kept by the folds
themselves, each inserting above the last. `check` reads the fragments and writes nothing; it says
what `fold` would refuse.
"""

import logging
import subprocess
from pathlib import Path
from typing import Annotated

import typer

log = logging.getLogger("changelog_fold")

FRAGMENTS = Path("docs/changelog.d")
"""Where a branch writes its entry, one file per change, named for its item."""

CHANGELOG = Path("docs/CHANGELOG.md")
"""The assembled changelog. Only a fold writes it; a branch never does."""

HEADING = "## Unreleased"
"""The heading a fold inserts under. A release renames it to the version; the next fold makes it again."""

KEPT = frozenset({"README.md"})
"""Names under FRAGMENTS that are not fragments."""

app = typer.Typer(add_completion=False)


@app.callback()
def main() -> None:
    """The changelog's fragments, and folding them in."""


def fragments(root: Path) -> list[Path]:
    """Every fragment under `root`, in the order a fold takes them: by name."""
    if not root.is_dir():
        return []
    return sorted(p for p in root.glob("*.md") if p.name not in KEPT)


def refusals(path: Path, text: str) -> list[str]:
    """What is wrong with one fragment's text, each reason in full. Empty means it passes."""
    said: list[str] = []
    body = text.strip()
    if not body:
        said.append(f"{path}: empty")
        return said
    if not body.startswith("- "):
        said.append(f"{path}: an entry is a bullet, and this one starts {body[:20]!r}")
    if body.startswith("#"):
        said.append(f"{path}: a fragment carries no heading; the fold supplies it")
    return said


def read(paths: list[Path]) -> tuple[list[tuple[Path, str]], list[str]]:
    """Each fragment with its text, and every refusal over the lot."""
    entries: list[tuple[Path, str]] = []
    said: list[str] = []
    for path in paths:
        text = path.read_text(encoding="utf-8")
        bad = refusals(path, text)
        said.extend(bad)
        if not bad:
            entries.append((path, text.strip()))
    return entries, said


def insert(changelog: str, entries: list[str]) -> str:
    """`changelog` with `entries` placed directly under HEADING, newest fold first."""
    lines = changelog.split("\n")
    try:
        at = lines.index(HEADING)
    except ValueError as exc:
        raise typer.BadParameter(f"{CHANGELOG} has no {HEADING!r} heading to fold under") from exc
    block: list[str] = []
    for entry in entries:
        block.extend(["", entry])
    return "\n".join(lines[: at + 1] + block + lines[at + 1 :])


@app.command()
def check(
    root: Annotated[Path, typer.Option(help="where the fragments are")] = FRAGMENTS,
) -> None:
    """Read the fragments and say what a fold would refuse. Writes nothing."""
    paths = fragments(root)
    entries, said = read(paths)
    for line in said:
        log.error("%s", line)
    log.info("%d fragment(s), %d ready, %d refused", len(paths), len(entries), len(said))
    if said:
        raise typer.Exit(1)


@app.command()
def fold(
    root: Annotated[Path, typer.Option(help="where the fragments are")] = FRAGMENTS,
    changelog: Annotated[Path, typer.Option(help="the changelog to write")] = CHANGELOG,
    remove: Annotated[bool, typer.Option(help="git rm the folded fragments")] = True,
) -> None:
    """Insert every fragment under `## Unreleased` and remove the fragments folded."""
    paths = fragments(root)
    if not paths:
        log.info("no fragments under %s; nothing to fold", root)
        return
    entries, said = read(paths)
    if said:
        for line in said:
            log.error("%s", line)
        raise typer.Exit(1)
    written = insert(changelog.read_text(encoding="utf-8"), [text for _, text in entries])
    changelog.write_text(written, encoding="utf-8")
    folded = [str(path) for path, _ in entries]
    if remove:
        subprocess.run(["git", "rm", "-q", "--", *folded], check=True)
    log.info("folded %d fragment(s) into %s: %s", len(folded), changelog, ", ".join(folded))


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    app()
