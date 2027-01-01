# Changelog fragments

A change's changelog entry is written here, as a file of its own, named for the item it belongs to:
`RM412.md`, or a short upper-case slug where no item owns it (`LEAK_GATE.md`). The file holds the
entry and nothing else — the bullet exactly as it will read in `docs/CHANGELOG.md`, no heading:

```markdown
- **An exome told by its exon share** (RM412). `just_vcf.sniff` now reads ... Minor.
```

**Why it is not written into `docs/CHANGELOG.md` directly.** Every branch used to insert its entry at
the top of `## Unreleased`, which is one line for all of them. Of the 156 merges in the three weeks to
2027-01-01, **79 had both sides editing that file**: a conflict to resolve by hand each time, with an
entry to lose each time. Two branches cannot collide on distinct file names.

**Folding them in.** The lead runs this on `main` after a landing, in a commit of its own:

```bash
uv run python scripts/changelog_fold.py fold
```

It inserts every fragment at the top of `## Unreleased` in file-name order and `git rm`s the ones it
folded, so this directory is empty between landings. `check` says what `fold` would refuse (an empty
fragment, one that is not a bullet, one carrying a heading) and writes nothing.
