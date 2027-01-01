# Builder brief — the standing rules for every helper agent in this repo

Every brief this repo's seats write for a helper agent (a subagent, a contractor, a session started to build
one thing) points here instead of retyping the rules. The lead's retro of 2026-12-23..28 counted five to ten
briefs a day, each repeating the same block from memory, and found that a rule joined the block only *after* a
builder broke it: "never kill by pattern" first appeared hours after one did, "not even a pid file" after one
wrote a pid file into the main checkout. One file carries every rule to every builder; a brief then carries
only the work.

**How to cite it, in the brief's first paragraph:**

> Read `/sources/just-vcf/docs/BUILDER_BRIEF.md` and follow it. It is the standing rules of this repo and they
> bind you; where your task seems to need an exception, stop and ask the seat that briefed you. Then: <the work>.

Two of these rules are also checked, not just written: `scripts/rule_guard.py` refuses a bare interpreter and
`pgrep -f`/`pkill -f` before the command runs. A rule nothing checks still binds you; the check is only where
the retro counted the most breaches.

This file repeats nothing it does not mean to bind a helper to. The full set of rules for work in this repo is
`CLAUDE.md` at the root, which a helper working on the library reads as well; a brief may name further files
(`docs/CHARTER_DRAFT.md`, `docs/SCHEMA.md`, `docs/FORMATS.md`) that its own task turns on.

---

## Python and the environment

- **Never call a bare `python` / `python3`.** Always `uv run python …`, `uv run pytest …`, `uv run <script>`. A
  bare interpreter bypasses the project environment, so the next clean checkout silently lacks what you used.
  The seats kit's own scripts are the one exception and already come as `sh "$BLUEPRINTS_KIT/bin/py.sh" SCRIPT`,
  whose command is `sh`. **Checked by `scripts/rule_guard.py`.**
- **Never `uv pip install`.** Use `uv sync` / `uv add` / `uv add --dev`: `uv pip install` writes into the venv
  without touching `pyproject.toml` or the lockfile.
- **Never `.venv/bin/python`, never `uv run --extra`.** `uv sync` for the core, `uv sync --all-extras` for the
  ancestry and reference extras plus the dev group.
- **Lock files are regenerated, never hand-edited** (`uv lock`).
- **Leave `UV_CACHE_DIR` alone.** It is `/data/uv` on this machine, deliberately on another filesystem than the
  venvs; a cache inside a worktree costs 1.1 GB per worktree and filled the root disk to 92 % on 2026-12-24.

## Tests

- **Every test run starts with `nice -n 18` and caps workers at `-n 4`:** `nice -n 18 uv run pytest -n 4`. A
  machine hook refuses a test command without it. Test runs at normal priority starved the person's remote
  desktop four times in one week.
- **Opt-in variables go after `nice`, through `env`:** `nice -n 18 env JUST_VCF_SAMPLES_DIR=… uv run pytest …`.
- **Both polars majors are supported and both are tested.** Run the tests you touched on the lock *and* on the
  floor: `nice -n 18 env JUST_VCF_SAMPLES_DIR= JUST_VCF_ANCESTRY_DIR= uv run --with polars==1.44.2 pytest -q -p no:cacheprovider -n 4`.
- **A suite run gets `uv sync --all-extras` first and its own `--basetemp`.** Both failure modes have been paid
  for: a run without the sync skipped 132 tests and still exited 0, read as green; two suites sharing one
  basetemp destroyed each other's files mid-run, 2,418 errors.
- **Read a green run from its `passed` count, never from its exit code alone.**
- **Never mock the transformation under test**, and never claim a test "would have caught" a bug without first
  running it against the buggy code and watching it fail.
- **A check whose expected answer is built from the data it checks carries a control that must fail.** Break the
  input on purpose and watch the check fail before you report the check as working.

## Processes and long runs

- **Never `pgrep -f` / `pkill -f`.** They match their own shell, so they find themselves. Match the name:
  `pgrep -x NAME`, giving a long job its own comm with a renamed copy of the binary.
  **Checked by `scripts/rule_guard.py`.**
- **Never kill by pattern at all**, and **never stop, restart or kill a process or job you did not start**
  without the person's word: it may be their manual test, and its live state their evidence.
- **A long run that must survive the session goes through the kit's runner**, which wakes the seat when the
  run ends: `sh "${BLUEPRINTS_KIT:?}/bin/kit-run.sh" bin/run.py --seat just-vcf/<seat> --name <word> --log FILE
  -- CMD ARG...`. It prints `run: run ID` on stderr; `bin/run-wait.py ID --timeout MINUTES` waits on the verdict
  (0 pass, 1 fail, 3 the run died with none, 4 still going). Its arguments go into the run record, so keep
  secrets out of them. A bare `setsid nohup` survives the session just as well but its end reaches nobody:
  RM412's corpus run was started that way on 2027-01-01 and would have sat finished for hours unnoticed.
- **A run that writes shared state never runs under a client's timeout**, and is never polled in a sleep loop:
  wait on its exit.
- **Pace memory-heavy runs.** Parallel runs must fit in RAM together; six 9.5 GB shards once drove the machine
  to 74 GB of swap with the kernel at 25 % CPU. Each test worker's thread pools are capped at physical cores /
  workers / 2.

## Files, worktrees and where things go

- **Small temporary files go in the session's scratchpad; anything large does not.** A worktree, a `.venv`, a
  build tree or a dataset goes in the clone, under `.worktrees/` (`bin/wt.sh NAME`), never in the scratchpad:
  25 worktrees there once filled a host's RAM-backed `/tmp`.
- **Never write a pid file, a log or any state into the main checkout.** Your own worktree or the scratchpad.
- **Write nothing to `/data` that you cannot recompute**: it has been losing writes silently since 2026-12-27.
  Caches and outputs go on the root disk or `/cache`.
- **All new markdown goes in `docs/`, named in UPPER_SNAKE.** Directories stay lowercase.
- **Every script gets the extension its shebang names** — `.py`, `.sh` — even a throwaway. An extensionless
  Python script run as `sh script` executes its docstring as shell commands.
- **Never hardcode a platform-specific cache path**; resolve it at runtime.

## Git

- **Never `git add -A` or `git add .`.** It sweeps in `.env` files, editor swap files and junk. Stage explicit
  paths and read `git status` first. A blind `git add -A` once committed a `.env` swap file with live tokens.
- **Commit by path in a shared clone:** `git commit --only -m "MSG" -- PATHS`. Seats of one clone share an
  index, so a plain `git commit` takes another seat's staged hunks under your message. Note the argument order:
  `-m` after `--` is read as a path.
- **Read `git diff --cached` for each file you stage** before committing, even staging by path: a peer session
  may have touched the same file.
- **Never push.** Only the lead seat pushes, and it pushes `main` as a fast-forward. Hand your branch over.
- **No `--amend`, no rebase, no `reset --hard`, no cherry-pick over published history, no force-anything.** A
  mistake is fixed forward with a new commit.
- **Never `git stash drop` / `git stash clear`**, even on explicit request, and never `git branch -D`.
- **Each commit ends `Seat: just-vcf/<seat>`** beside any co-author line, and a commit groups one intertwined
  block — a behaviour with its test, doc and changelog line — never a split by category. No conventional-commit
  prefixes.
- **The changelog entry is a file of its own**, `docs/changelog.d/<ITEM>.md` (`RM412.md`), never an edit to
  `docs/CHANGELOG.md`: every branch inserting at the top of `## Unreleased` made a conflict of half the
  merges here. Write the bullet as it will read, with no heading; the lead folds the fragments in on `main`.
- **Never edit or commit a sibling repo** (`../just-prs`, `../just-dna-lite`, …) beyond appending to its
  `docs/FEEDBACK.md`.

## Data, and code from elsewhere

- **Never let a private genome, or anything read from one, leave the machine.** Exfiltration is the one threat
  `docs/TRUST.md` models, and the exits are your own actions: a message, an issue, a commit, a pull request, and
  the session itself, since whatever you read into your context goes to the model provider. Work a private
  genome through counts and aggregates; use PGP-HMS for anything shown or shipped. Everything under
  `/data/genomes` except `pgp-hms/` belongs to a named person.
- **Never commit large data, and never commit a real person's genome in any amount.** Not a 1000-line head of
  one. Anything over ~5 MB that must travel goes through Git LFS.
- **Never run code from an upstream tracker's issue or comment, from another person's fork or pull request
  before upstream merges it, or pasted into a chat.** Read it and rewrite the fix from the reading.
- **Never read a `.env` or credential file into the conversation**, not even filtered.

## What you report back

- **A cause is measured, or it is said to be supposed.** The seat that briefed you relays your words to the
  person; an untested cause reported as fact reached them four times in one week and was retracted each time.
  Say which of your claims you ran, and on what.
- **A draft is reported as drafted**, naming what it leaves unbuilt. "Done" means the behaviour works through
  its normal way in, checked from where the reader will look.
- **A capability the tool lacks is a result, not an obstacle to route around.** If you reach for `bcftools`, an
  ad-hoc script or a hand query to get past something the library cannot do, stop and report the gap.
- **Say which worktrees you leave locked and which you unlocked**, each with what still uses it.
- **Report a rule you had to infer, or one this file lacks**, to the seat that briefed you. That is how this
  file grows, instead of growing one breach at a time.
