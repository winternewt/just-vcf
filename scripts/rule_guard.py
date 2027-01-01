#!/usr/bin/env python3
"""A PreToolUse guard for this clone: it refuses the two commands that keep slipping past the briefs.

The lead's weekly retro of 2026-12-23..28 (desk #1507, finding 2) counted, in six days and only where the
builder confessed: bare `python3` by the lead and at least nine builders, and `pgrep -f` three times. Both are
standing rules that every brief repeats and nothing enforced. This is the enforcement, the cheap half of desk
#1508's option 3.

What it refuses, in a Bash command's *command position* only:

1. A bare `python` / `python3` / `python3.12` interpreter (just-vcf CLAUDE.md §2: "Never call bare python /
   python3 ... A bare interpreter bypasses the project environment"). Run it through a project runner:
   `uv run python ...`. The kit's scripts are the documented exception and already come as `sh bin/py.sh ...`,
   whose command word is `sh`, so they pass untouched.
2. `pgrep -f` / `pkill -f` (the person's global rules: "Never `pgrep -f` / `pkill -f`: they match their own
   shell"). Match the process name instead: `pgrep -x NAME`.

What it deliberately does NOT read, so it never refuses a command that only *mentions* one of them: a heredoc
body, a quoted argument, a commit message, a `$(...)` substitution, anything inside a script file. Wrappers
(`env`, `nice`, `timeout`, `sudo`, `setsid`, ...) and project runners (`uv run`, `poetry run`, ...) are stepped
over, and `bash -c TEXT` and `eval TEXT` are read inside, three deep.

It fails open: any error at all and the call is allowed, because a guard that breaks every seat in the clone
costs more than the rule it enforces.

Install (this clone only; `.claude/settings.local.json` is untracked, so each clone installs its own):

    "PreToolUse": [{"matcher": "Bash", "hooks": [
      {"type": "command", "command": "python3 /sources/just-vcf/scripts/rule_guard.py", "timeout": 10}]}]

Check it after any edit:  nice -n 18 uv run python scripts/rule_guard.py --selftest
"""

from __future__ import annotations

import json
import os
import re
import shlex
import sys

WRAPPERS = {"env", "nice", "timeout", "ionice", "taskset", "chrt", "stdbuf", "time", "sudo", "command",
            "exec", "nohup", "setsid", "xvfb-run"}
# Wrapper options that swallow the next word, so it is not mistaken for the command.
WRAPPER_VALUED = {"-n", "--adjustment", "-u", "-g", "-s", "--signal", "-k", "-c", "--class", "-p", "-i"}
# runner -> the subcommand that precedes the program, or None when the program follows directly.
RUNNERS = {"uv": "run", "poetry": "run", "pixi": "run", "pdm": "run", "hatch": "run", "rye": "run"}
RUNNER_VALUED = {"--with", "--python", "-p", "--project", "--directory", "--extra", "--group", "--package",
                 "--env-file", "--index", "--from", "--no-project", "-C"}
SHELLS = {"bash", "sh", "zsh", "dash"}
# Shell keywords and groupings that stand in front of a command without being one.
KEYWORDS = {"if", "then", "else", "elif", "fi", "while", "until", "do", "done", "case", "esac",
            "select", "function", "coproc", "!", "{", "}", "[[", "]]"}
PYTHON = re.compile(r"^python[\d.]*$")
ENV_ASSIGN = re.compile(r"^[A-Za-z_]\w*=")

DENY_PYTHON = (
    "just-vcf never calls a bare interpreter: it bypasses the project environment, so the next clean checkout "
    "silently lacks what the command needed (CLAUDE.md \u00a72). Run it through the project runner instead: "
    "uv run python ... . The kit's own scripts are the exception and already run as "
    "sh \"$BLUEPRINTS_KIT/bin/py.sh\" SCRIPT. Refused clause: {}")
DENY_PGREP = (
    "{0} -f matches the shell that runs it, so it finds itself and can kill the wrong process (the person's "
    "global rules). Match the process name instead: {0} -x NAME, giving a long job its own comm with a renamed "
    "copy of the binary. Refused clause: {1}")


def clauses(command: str) -> list[str]:
    """The command's clauses. Heredoc bodies are dropped whole and the split happens outside quotes, so a
    program named inside a quoted argument, a commit message or a written file is never read as a command."""
    kept, delim = [], None
    for line in command.split("\n"):
        if delim is not None:
            if line.strip() == delim:
                delim = None
            continue
        m = re.search(r"<<-?\s*['\"]?(\w+)['\"]?", line)
        if m:
            delim = m.group(1)
            line = line[: m.start()]
        kept.append(line)
    text = "\n".join(kept)
    parts, cur, quote, i = [], [], None, 0
    while i < len(text):
        ch = text[i]
        if quote:
            cur.append(ch)
            if ch == "\\" and quote == '"' and i + 1 < len(text):
                cur.append(text[i + 1])
                i += 1
            elif ch == quote:
                quote = None
        elif ch in "'\"":
            quote = ch
            cur.append(ch)
        elif ch == "\\" and i + 1 < len(text):
            cur.append(ch)
            cur.append(text[i + 1])
            i += 1
        elif ch in ";&|\n":
            parts.append("".join(cur))
            cur = []
        else:
            cur.append(ch)
        i += 1
    parts.append("".join(cur))
    return [p for p in parts if p.strip()]


def words(clause: str) -> list[str]:
    clause = clause.strip().lstrip("({").rstrip(")}").strip()
    try:
        w = shlex.split(clause, posix=True)
    except ValueError:
        w = clause.split()
    return [x for x in w if x not in (")", "}")]


def head(w: list[str]) -> tuple[str, list[str], bool]:
    """(basename of the clause's command, its words from the command on, whether a project runner precedes it).

    Env assignments, wrappers and runners are stepped over. An empty clause gives ("", [], False)."""
    i, via_runner = 0, False
    while i < len(w):
        token = w[i]
        base = os.path.basename(token)
        if ENV_ASSIGN.match(token) or token in KEYWORDS:
            i += 1
        elif base in WRAPPERS:
            i += 1
            while i < len(w) and (w[i].startswith("-") or re.match(r"^[\d.]+[smhd]?$", w[i])):
                i += 2 if w[i] in WRAPPER_VALUED and i + 1 < len(w) else 1
        elif base in RUNNERS:
            i += 1
            if RUNNERS[base] and i < len(w) and w[i] == RUNNERS[base]:
                i += 1
            while i < len(w) and w[i].startswith("-"):
                i += 2 if w[i] in RUNNER_VALUED and i + 1 < len(w) else 1
            via_runner = True
        else:
            break
    if i >= len(w):
        return "", [], via_runner
    return os.path.basename(w[i]), w[i:], via_runner


def full_flag(args: list[str]) -> bool:
    """Whether pgrep/pkill was given --full, as its own flag or bundled into a short group (-af)."""
    for a in args:
        if a == "--full" or a.startswith("--full="):
            return True
        if a == "--":
            return False
        if a.startswith("-") and not a.startswith("--") and "f" in a[1:]:
            return True
    return False


def offence(command: str, depth: int = 0) -> tuple[str, str] | None:
    """(rule, the clause that breaks it) for the first clause that breaks one, else None."""
    for clause in clauses(command):
        w = words(clause)
        base, rest, via_runner = head(w)
        if not base:
            continue
        if PYTHON.match(base) and not via_runner:
            return "python", clause.strip()
        if base in ("pgrep", "pkill") and full_flag(rest[1:]):
            return base, clause.strip()
        if base in SHELLS and depth < 3:
            for j in range(1, len(rest) - 1):
                if re.match(r"^-[a-z]*c[a-z]*$", rest[j]):
                    inner = offence(rest[j + 1], depth + 1)
                    if inner:
                        return inner
                    break
        elif base == "eval" and depth < 3:
            inner = offence(" ".join(rest[1:]), depth + 1)
            if inner:
                return inner
    return None


def decide(tool: str, tool_input: dict) -> tuple[str, str] | None:
    if tool != "Bash":
        return None
    command = tool_input.get("command")
    if not isinstance(command, str) or not command.strip():
        return None
    found = offence(command)
    if not found:
        return None
    rule, clause = found
    if rule == "python":
        return "deny", DENY_PYTHON.format(clause)
    return "deny", DENY_PGREP.format(rule, clause)


def main() -> None:
    try:
        call = json.load(sys.stdin)
        verdict = decide(call.get("tool_name", ""), call.get("tool_input") or {})
    except Exception:
        verdict = None          # fail open: a broken guard must not stop the clone's work
    if verdict:
        print(json.dumps({"hookSpecificOutput": {"hookEventName": "PreToolUse",
                                                 "permissionDecision": verdict[0],
                                                 "permissionDecisionReason": verdict[1]}}))
    sys.exit(0)


CASES = [
    # the two rules, plainly broken
    ("Bash", {"command": "python3 -c 'print(1)'"}, "deny"),
    ("Bash", {"command": "python script.py"}, "deny"),
    ("Bash", {"command": "python3.12 -m json.tool f.json"}, "deny"),
    ("Bash", {"command": "cd /sources/just-vcf && python3 - <<'EOF'\nprint(1)\nEOF"}, "deny"),
    ("Bash", {"command": "JUST_VCF_CACHE_DIR=/tmp/x python3 go.py"}, "deny"),
    ("Bash", {"command": "nice -n 18 python3 go.py"}, "deny"),
    ("Bash", {"command": "setsid nohup python3 go.py &"}, "deny"),
    ("Bash", {"command": "/usr/bin/python3 go.py"}, "deny"),
    ("Bash", {"command": "bash -c 'python3 go.py'"}, "deny"),
    ("Bash", {"command": "eval python3 go.py"}, "deny"),
    ("Bash", {"command": "ls && python3 go.py"}, "deny"),
    ("Bash", {"command": "pgrep -f suite.sh"}, "deny"),
    ("Bash", {"command": "pkill -f 'uv run pytest'"}, "deny"),
    ("Bash", {"command": "pgrep -af rm408"}, "deny"),
    ("Bash", {"command": "pgrep --full rm408"}, "deny"),
    ("Bash", {"command": "until ! pgrep -f worker >/dev/null; do sleep 2; done"}, "deny"),
    ("Bash", {"command": "if pgrep -f worker; then echo up; fi"}, "deny"),
    ("Bash", {"command": "while python3 poll.py; do sleep 1; done"}, "deny"),
    # the sanctioned ways, which must pass
    ("Bash", {"command": "uv run python -c 'print(1)'"}, None),
    ("Bash", {"command": "nice -n 18 uv run python scripts/format_registry.py"}, None),
    ("Bash", {"command": "uv run --with polars==1.44.2 python go.py"}, None),
    ("Bash", {"command": "poetry run python go.py"}, None),
    ("Bash", {"command": "sh \"$BLUEPRINTS_KIT/bin/py.sh\" \"$BLUEPRINTS_KIT/classes/desk/ask.py\" x"}, None),
    ("Bash", {"command": "nice -n 18 uv run pytest -n 4"}, None),
    ("Bash", {"command": "pgrep -x rm408suite"}, None),
    ("Bash", {"command": "pkill -x myworker"}, None),
    ("Bash", {"command": "pgrep -u mau -x python3"}, None),
    ("Bash", {"command": "until ! pgrep -x rm408suite >/dev/null; do sleep 2; done"}, None),
    ("Bash", {"command": "if uv run python check.py; then echo ok; fi"}, None),
    # named, never run: the guard must not read a mention as a command
    ("Bash", {"command": "grep -rn 'python3 -c' docs/"}, None),
    ("Bash", {"command": "echo 'never run python3 directly'"}, None),
    ("Bash", {"command": "git commit -m 'Drop the bare python3 call and the pgrep -f waiter' -- a.py"}, None),
    ("Bash", {"command": "cat > note.md <<'EOF'\nrun python3 go.py\npgrep -f worker\nEOF"}, None),
    ("Bash", {"command": "sed -i 's/python3/uv run python/' run.sh"}, None),
    # other tools and empty input are not this guard's business
    ("Read", {"file_path": "/sources/just-vcf/scripts/rule_guard.py"}, None),
    ("Bash", {"command": ""}, None),
    ("Bash", {}, None),
]


def selftest() -> int:
    bad = 0
    for tool, tool_input, want in CASES:
        got = decide(tool, tool_input)
        got_kind = got[0] if got else None
        if got_kind != want:
            bad += 1
            print(f"FAIL want={want} got={got_kind}: {tool} {tool_input}")
    print(f"{len(CASES) - bad}/{len(CASES)} cases pass")
    return 1 if bad else 0


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        sys.exit(selftest())
    main()
