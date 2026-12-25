#!/usr/bin/env bash
# stop_hook.sh -- the solo profile's push request (sstandards process P1 §4.1).
#
# Registered as a Claude Code Stop hook (see stop_hook_settings.json). When the
# session is about to stop on a milestone branch with a clean tree and commits
# that origin does not have, it asks Claude to push them, fast-forward only. It
# never pushes itself, and it is silent on the default branch: that push is the
# release cut's and is asked for. Not installed under the handoff profile.

set -uo pipefail

# ---- Repository setting: the same value as in close.sh -----------------------
BRANCH_PATTERN='^(release|hotfix)/'       # the milestone branch (standard §6.3)
# ------------------------------------------------------------------------------

input="$(cat)"
# Do not ask twice: a second stop after the request passes through.
echo "$input" | grep -Eq '"stop_hook_active"[[:space:]]*:[[:space:]]*true' && exit 0

cd "${CLAUDE_PROJECT_DIR:-.}" || exit 0
# Not `git rev-parse --abbrev-ref HEAD`: where a tag differs from the branch only
# by case (P1, p1) on a file system that ignores case, it answers `heads/p1`.
branch="$(git branch --show-current 2>/dev/null)" || exit 0
git remote get-url origin >/dev/null 2>&1 || exit 0         # no origin: nothing to ask
[ -n "$branch" ] || exit 0                              # detached: nothing to push
echo "$branch" | grep -Eq "$BRANCH_PATTERN" || exit 0   # not a milestone branch
[ -z "$(git status --porcelain 2>/dev/null)" ] || exit 0  # work in progress: not yet

case "$branch" in main|master) exit 0 ;; esac
export GIT_TERMINAL_PROMPT=0

# Ask the remote itself where the branch is and which branch is its default:
# the local origin/<branch> may be stale. Offline, fall back to the local refs.
if remote="$(git ls-remote --symref origin HEAD "refs/heads/$branch" 2>/dev/null)"; then
  default="$(printf '%s\n' "$remote" | sed -n 's|^ref: refs/heads/\(.*\)[[:space:]]HEAD$|\1|p')"
  remote_sha="$(printf '%s\n' "$remote" | awk -v r="refs/heads/$branch" '$2 == r {print $1}')"
else
  default="$(git symbolic-ref --quiet --short refs/remotes/origin/HEAD 2>/dev/null)"
  default="${default#origin/}"
  remote_sha="$(git rev-parse --verify --quiet "refs/remotes/origin/$branch" 2>/dev/null || true)"
fi
[ "$branch" != "$default" ] || exit 0

if [ -z "$remote_sha" ]; then
  ahead="$(git rev-list --count HEAD --not --remotes=origin)"
elif [ "$remote_sha" = "$(git rev-parse HEAD)" ]; then
  exit 0
elif git merge-base --is-ancestor "$remote_sha" HEAD 2>/dev/null; then
  ahead="$(git rev-list --count "$remote_sha..HEAD")"
elif git merge-base --is-ancestor HEAD "$remote_sha" 2>/dev/null; then
  exit 0                                                # only behind: nothing to push
else
  echo "origin/$branch has commits this checkout does not have. Do not push: tell the user." >&2
  exit 2
fi
[ "$ahead" -gt 0 ] || exit 0

echo "$ahead commit(s) on $branch are not on origin. Push them: git push origin $branch (fast-forward only, never --force)." >&2
exit 2
