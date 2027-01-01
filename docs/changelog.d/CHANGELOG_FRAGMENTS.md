- **The changelog is assembled from fragments, so branches never edit it** (the lead's scaffolding work).
  A change's entry goes to `docs/changelog.d/<ITEM>.md`, and `scripts/changelog_fold.py fold` inserts every
  fragment at the top of `## Unreleased` on `main` and removes the fragments it folded. Measured before the
  change: of the 156 merges in the three weeks to 2027-01-01, 79 had both sides editing `docs/CHANGELOG.md`.
  Shown on a throwaway repository: two branches that each add an entry the old way conflict on that one file,
  while the same two branches' fragments merge clean. Repository machinery only; nothing in the package changes.
