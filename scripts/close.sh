#!/usr/bin/env bash
# close.sh -- close ONE item on the milestone branch (sstandards process P1 §5).
#
# Usage: scripts/close.sh --slug <slug> --tier S|M|L [options] <issue> "<Subject>"
#
#   --slug <slug>   the item's fragment: changes/<slug>.<type>.md
#   --tier S|M|L    the closure tier; goes into the commit subject
#   <issue>         the GitHub issue number (every item is an issue, standard §6.1)
#   <Subject>       an outcome sentence, WITHOUT the trailing parenthetical:
#                   the script appends "(#N, tier X)"
# Options:
#   --dry-run       run the preflight, print the sequence, change nothing
#   --skip-gate     do not run the gate (it was just run by hand)
#   --no-push       commit only; print the push and the close for the developer
#   --body "<text>" text for the commit body
#
# Preflight (nothing changes until every check passes), then:
#   gate -> one commit (backlog row included) -> push -> issue close -> verify
# The script makes the closing commit. Re-run after a refused push, it finds
# that commit at HEAD and carries on from the push.
# Exit 0 on success; non-zero with the reason and the recovery on stderr.

set -euo pipefail

# ---- Repository settings: the only lines a repository edits ------------------
DEFAULT_BRANCH="main"
BRANCH_PATTERN='^(release|hotfix)/'       # the milestone branch (standard §6.3)
GATE=(                                    # the gate of CLAUDE.md "Commands"
  ".venv/bin/ruff check sbeam/ sbeam_tools/ tests/"
  ".venv/bin/pyright"
  ".venv/bin/python -m pytest -q"
)
BACKLOG_CMD=""   # regenerates the backlog view; the issue number is appended.
                 # Empty when the backlog has no per-item rows.
# ------------------------------------------------------------------------------

TYPES="added changed fixed removed breaking"
MAX_WORDS=60
MAX_SUBJECT=100

die()  { echo "close.sh: $1" >&2; [ -n "${2:-}" ] && echo "  recovery: $2" >&2; exit 1; }
step() { echo; echo "== $1"; }

slug=""; tier=""; dry=0; skip_gate=0; no_push=0; body=""; args=()
while [ $# -gt 0 ]; do
  case "$1" in
    --slug|--tier|--body)
      [ $# -ge 2 ] || die "$1 needs a value" "see --help"
      case "$1" in --slug) slug="$2" ;; --tier) tier="$2" ;; --body) body="$2" ;; esac
      shift 2 ;;
    --dry-run)   dry=1; shift ;;
    --skip-gate) skip_gate=1; shift ;;
    --no-push)   no_push=1; shift ;;
    -h|--help)   sed -n '2,21p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    --*)         die "unknown option $1" "see --help" ;;
    *)           args+=("$1"); shift ;;
  esac
done

[ "${#args[@]}" -eq 2 ] || die "expected <issue> \"<Subject>\", got ${#args[@]} argument(s)" "see --help"
issue="${args[0]}"; subject="${args[1]}"
[ -n "$slug" ] || die "--slug is required" "name the fragment: changes/<slug>.<type>.md"
case "$tier" in S|M|L) ;; *) die "--tier must be S, M or L" ;; esac
case "$issue" in ''|*[!0-9]*) die "issue must be a number, got '$issue'" ;; esac
[ -n "$subject" ] || die "the subject is empty"

cd "$(git rev-parse --show-toplevel)"

# ---- Preflight ---------------------------------------------------------------
step "preflight"

# Not `git rev-parse --abbrev-ref HEAD`: where a tag differs from the branch only
# by case (P1, p1) on a file system that ignores case, it answers `heads/p1`.
branch="$(git branch --show-current)"
[ -n "$branch" ] || die "HEAD is detached" "switch to the milestone branch"
[ "$branch" != "$DEFAULT_BRANCH" ] || die "on $DEFAULT_BRANCH" "switch to the milestone branch"
echo "$branch" | grep -Eq "$BRANCH_PATTERN" \
  || die "branch '$branch' is not a milestone branch ($BRANCH_PATTERN)" "switch to the milestone branch"

fragment=""; count=0
for t in $TYPES; do
  if [ -f "changes/$slug.$t.md" ]; then fragment="changes/$slug.$t.md"; count=$((count + 1)); fi
done
[ "$count" -eq 1 ] || die "found $count fragments for slug '$slug', need exactly one" \
  "write changes/$slug.<type>.md, <type> one of: $TYPES"
bullets="$(grep -c '^- ' "$fragment" || true)"
[ "$bullets" -eq 1 ] || die "$fragment has $bullets bullets, need exactly one"
words=$(( $(wc -w < "$fragment") - 1 ))
[ "$words" -le "$MAX_WORDS" ] || die "$fragment has $words words, limit $MAX_WORDS" "shorten the bullet"

# The commit takes every change in the tree. A new file is staged by hand first,
# so that nothing unseen (a gate artefact, a stray download) goes in with the item.
untracked="$(git ls-files --others --exclude-standard)"
[ -z "$untracked" ] || die "untracked files:
$untracked" "git add what belongs to this item; delete or ignore the rest; then re-run"

full_subject="$subject (#$issue, tier $tier)"
[ "${#full_subject}" -le "$MAX_SUBJECT" ] \
  || die "subject is ${#full_subject} characters, limit $MAX_SUBJECT" "shorten: $full_subject"

gh auth status >/dev/null 2>&1 || die "gh is not authenticated" "gh auth login"
state="$(gh issue view "$issue" --json state --jq .state 2>/dev/null)" \
  || die "cannot read issue #$issue" "gh issue view $issue"
[ "$state" = "OPEN" ] || die "issue #$issue is $state, not OPEN"

remote_line="$(git ls-remote origin "refs/heads/$branch" 2>/dev/null)" \
  || die "cannot reach origin" "check the network and 'git remote -v', then re-run"
remote_sha="${remote_line%%[[:space:]]*}"
if [ -n "$remote_sha" ]; then
  git merge-base --is-ancestor "$remote_sha" HEAD 2>/dev/null \
    || die "origin/$branch has commits this checkout does not" "git pull --ff-only, then re-run"
fi

# The script makes the closing commit. A clean tree is accepted only when that
# commit is already at HEAD and unpushed: the re-run after a refused push.
resume=0
if [ -z "$(git status --porcelain)" ]; then
  [ "$(git log -1 --format=%s)" = "$full_subject" ] \
    || die "nothing to commit, and HEAD is not this item's closing commit" \
           "leave the item's work uncommitted: close.sh makes the one closing commit"
  [ "$remote_sha" != "$(git rev-parse HEAD)" ] \
    || die "nothing to land: the closing commit is already on origin/$branch"
  resume=1
fi
echo "branch $branch · fragment $fragment ($words words) · subject ${#full_subject} chars"

if [ "$dry" -eq 1 ]; then
  step "dry run: nothing changed. The sequence would be"
  if [ "$skip_gate" -eq 0 ] && [ "${#GATE[@]}" -gt 0 ]; then
    for g in "${GATE[@]}"; do echo "  gate    $g"; done
  fi
  if [ "$resume" -eq 1 ]; then
    echo "  commit  (already made: $(git rev-parse --short HEAD))"
  else
    [ -z "$BACKLOG_CMD" ] || echo "  backlog $BACKLOG_CMD $issue"
    echo "  commit  $full_subject"
  fi
  if [ "$no_push" -eq 1 ]; then
    echo "  stop    --no-push: the push and the close are left for the developer"
  else
    echo "  push    git push origin $branch"
    echo "  close   gh issue close $issue"
    echo "  verify  tree clean, origin/$branch at HEAD, issue #$issue CLOSED"
  fi
  exit 0
fi

# ---- Gate --------------------------------------------------------------------
if [ "$skip_gate" -eq 0 ] && [ "${#GATE[@]}" -gt 0 ]; then
  step "gate"
  for g in "${GATE[@]}"; do
    echo "-- $g"
    bash -c "$g" || die "gate failed: $g" "fix it and re-run; nothing was committed"
  done
  left="$(git ls-files --others --exclude-standard)"
  [ -z "$left" ] || die "the gate left new untracked files:
$left" "delete them or add them to .gitignore, then re-run; nothing was committed"
fi

# ---- Commit (the backlog row leaves in the closing commit) -------------------
step "commit"
if [ "$resume" -eq 1 ]; then
  echo "the closing commit is already at HEAD"
else
  if [ -n "$BACKLOG_CMD" ]; then
    bash -c "$BACKLOG_CMD $issue" || die "backlog command failed" "nothing was committed"
  fi
  git add -A
  git status --short
  if [ -n "$body" ]; then
    git commit -q -m "$full_subject" -m "$body" || die "commit failed" "git status; nothing was pushed"
  else
    git commit -q -m "$full_subject" || die "commit failed" "git status; nothing was pushed"
  fi
fi
sha="$(git rev-parse --short HEAD)"
git log --oneline -1

if [ "$no_push" -eq 1 ]; then
  step "stopped before the push (--no-push). Left for the developer"
  echo "  git push origin $branch"
  echo "  gh issue close $issue --comment \"Closed by $sha on $branch\""
  exit 0
fi

# ---- Push --------------------------------------------------------------------
step "push"
git push origin "refs/heads/$branch" || die "push refused" \
  "the commit $sha is local; git pull --ff-only, then git push origin $branch (never --force)"

# ---- Issue close -------------------------------------------------------------
step "close"
gh issue close "$issue" --comment "Closed by $sha on $branch" \
  || die "could not close #$issue" "gh issue close $issue --comment \"Closed by $sha on $branch\""

# ---- Verify ------------------------------------------------------------------
step "verify"
[ -z "$(git status --porcelain)" ] || die "the tree is not clean after the commit" "git status"
[ "$(git ls-remote origin "refs/heads/$branch" | cut -f1)" = "$(git rev-parse HEAD)" ] \
  || die "origin/$branch is not at $sha" "git push origin $branch"
state="$(gh issue view "$issue" --json state --jq .state)"
[ "$state" = "CLOSED" ] || die "issue #$issue is $state after the close"
echo "issue #$issue CLOSED"
echo "closed: $full_subject  [$sha on $branch]"
