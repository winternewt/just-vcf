# Strategy

Whom just-vcf serves, what it will not become, and why. Kept by the pm seat, written with the person one question at a
time; each answer is a decision in `docs/DECISIONS.md`. The charter (`docs/CHARTER_DRAFT.md`) stands above this file.

## Whom it serves, in order (D5, 2026-12-23)

1. **The sibling projects**, just-prs and just-dna-lite.
2. **Developers building genomics tools** on the package.
3. **People with their own genome files.**

The order settles a clash; it does not drop anyone. Read by the pm, not said by the person:

- A capability a sibling waits for goes ahead of one for outside developers, and both ahead of a new consumer format.
- Between two shapes that serve the siblings equally, the one an outside developer can rely on wins: a documented,
  typed interface, and breaks only where the changelog says so.
- A consumer layout nobody among the siblings needs is built when nothing above it waits.

## Open

- When the interface is promised stable (1.0). Asked 2026-12-23, on the desk as #962; default: once VRS 2.1 (RM316) and the new
  liftover (RM328) are in.
- The name and the README's first line say "into VCF"; the charter says the tables are the product.
- Whether an application ever stands in front of the library.
- Whether the table layout is offered as a standard for others to write.
