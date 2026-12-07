#!/bin/bash
#
# integrate.sh -- build a test bench out of star/main plus every open forward PR.
#
# WHY THIS IS A SCRIPT AND NOT A BRANCH
#   We tried a hand-maintained integration branch twice.  fcstrk14/star-sw sat
#   on main of 2026-09-22; fwd-integration-20261109 ended 22 ahead and 96
#   behind.  Both rotted faster than they were used.  A script that rebuilds the
#   bench from scratch in a minute cannot rot, and its run IS the cross-PR
#   conflict report.
#
# WHAT IT DOES
#   1. refuses to run with modified tracked files
#   2. fetches the remote (skip with -F)
#   3. checks out <remote>/main as a fresh branch, with NO upstream, so a bare
#      `git push` from the bench can never send 26 PRs' worth of commits
#   4. merges each branch from the list, in order, with --no-ff
#   5. on a conflict: aborts THAT merge, records which branch and which files,
#      and carries on, so one conflict does not cost the whole run.  -1 stops
#      at the first conflict instead.
#   6. writes INTEGRATION.txt -- every branch, every sha, what was skipped and
#      why -- so any number measured on this bench can be traced to an exact
#      set of PRs, and prints the list of packages to `cons +`.
#
# THE BENCH IS DISPOSABLE AND NEVER PUSHED.  Everything in it comes from a
# pushed branch; the only file it owns is INTEGRATION.txt, which is a receipt.
#
# Usage:
#   bash script/integrate.sh [-l list] [-r remote] [-b branch] [-F] [-1]
#   bash script/integrate.sh --discover      # candidate branches, then exit
#
set -u

REMOTE=star
LIST=""
BRANCH=""
DO_FETCH=1
STOP_FIRST=0
DISCOVER=0
PATCHDIR=""
NO_PATCHES=0

while [ $# -gt 0 ]; do
    case "$1" in
        -l) LIST="$2"; shift 2 ;;
        -r) REMOTE="$2"; shift 2 ;;
        -b) BRANCH="$2"; shift 2 ;;
        -F) DO_FETCH=0; shift ;;
        -1|--stop) STOP_FIRST=1; shift ;;
        -P) PATCHDIR="$2"; shift 2 ;;
        --no-patches) NO_PATCHES=1; shift ;;
        --discover) DISCOVER=1; shift ;;
        -h|--help) sed -n '2,40p' "$0"; exit 0 ;;
        *) echo "integrate.sh: unknown argument '$1'" >&2; exit 2 ;;
    esac
done

TOP=$(git rev-parse --show-toplevel 2>/dev/null)
if [ -z "$TOP" ]; then
    echo "integrate.sh: not inside a git work tree" >&2; exit 2
fi
cd "$TOP" || exit 2

if ! git rev-parse --verify --quiet "refs/remotes/$REMOTE/main" >/dev/null; then
    echo "integrate.sh: no $REMOTE/main in this tree.  Wrong remote name?" >&2
    git remote >&2
    exit 2
fi

if [ "$DISCOVER" = 1 ]; then
    echo "# candidate branches: $REMOTE/* not merged into $REMOTE/main"
    echo "# WARNING: a SQUASH-merged PR still looks unmerged here.  Cross-check"
    echo "# every line against the open-PR table before trusting it."
    git branch -r --no-merged "$REMOTE/main" \
        | sed -n "s|^ *$REMOTE/||p" \
        | grep -E '^(fwd|fst|ftt|fcs)' \
        | sort
    exit 0
fi

# ---------------------------------------------------------------- the list
if [ -z "$LIST" ]; then
    for cand in "$TOP/script/integrate_branches.txt" \
                "$(dirname "$0")/integrate_branches.txt"; do
        [ -f "$cand" ] && { LIST="$cand"; break; }
    done
fi
if [ -z "$LIST" ] || [ ! -f "$LIST" ]; then
    echo "integrate.sh: no branch list (looked for script/integrate_branches.txt)" >&2
    exit 2
fi

BRANCHES=$(sed -e 's/#.*//' -e 's/[[:space:]]*$//' "$LIST" | grep -v '^$')
N=$(printf '%s\n' "$BRANCHES" | grep -c .)
if [ "$N" = 0 ]; then
    echo "integrate.sh: branch list $LIST is empty" >&2; exit 2
fi

# ---------------------------------------------------------------- safety
DIRTY=$(git status --porcelain --untracked-files=no)
if [ -n "$DIRTY" ]; then
    echo "integrate.sh: tracked files are modified -- refusing to run." >&2
    echo "$DIRTY" | head -20 >&2
    exit 1
fi
if [ -e .git/MERGE_HEAD ]; then
    echo "integrate.sh: a merge is already in progress here." >&2; exit 1
fi

# ---------------------------------------------------------------- fetch
if [ "$DO_FETCH" = 1 ]; then
    echo "== fetching $REMOTE"
    if ! GIT_TERMINAL_PROMPT=0 git fetch --prune --no-tags "$REMOTE"; then
        echo "   fetch FAILED -- continuing with the refs already in this tree."
        echo "   The branch shas in INTEGRATION.txt may be behind the server."
        FETCH_NOTE="fetch FAILED; refs are whatever this tree already had"
    else
        FETCH_NOTE="fetched $(date '+%Y-%m-%d %H:%M:%S %Z')"
    fi
else
    FETCH_NOTE="fetch SKIPPED (-F); refs are whatever this tree already had"
fi

[ -n "$BRANCH" ] || BRANCH="fwd-integration-$(date +%Y%m%d)"
BASE=$(git rev-parse "$REMOTE/main")
BASE_SHORT=$(git rev-parse --short "$REMOTE/main")

echo "== base   $REMOTE/main = $BASE_SHORT  $(git log -1 --format=%ad --date=short "$REMOTE/main")"
echo "== branch $BRANCH"
git checkout -q -B "$BRANCH" "$REMOTE/main" || exit 1
# checkout -B off a remote-tracking ref SETS an upstream.  An integration
# branch with an upstream is one bare `git push` away from a disaster.
git branch --unset-upstream 2>/dev/null

# rerere makes the bench REPRODUCIBLE.  Several of these conflicts are the same
# reconcile every time -- #41 vs #49 in TrackFitter.h above all -- and a
# conflict skipped is a PR not in the bench, which cascades: skip #41 and #88
# and #89 conflict too, and then the planar A/B cannot be run at all.  Resolve
# each one ONCE by hand, and rerere replays it on every later run of this
# script in this tree.  The cache is .git/rr-cache, per tree, never committed.
git config --local rerere.enabled true
git config --local rerere.autoupdate true

# ---------------------------------------------------------------- merge loop
MERGED=""; SKIPPED=""; MISSING=""; CONFLICTS=""
n=0
for b in $BRANCHES; do
    n=$((n+1))
    ref="refs/remotes/$REMOTE/$b"
    if ! git rev-parse --verify --quiet "$ref" >/dev/null; then
        printf '%2d/%d  %-34s NO SUCH BRANCH on %s\n' "$n" "$N" "$b" "$REMOTE"
        MISSING="$MISSING$b
"
        continue
    fi
    sha=$(git rev-parse --short "$ref")
    behind=$(git rev-list --count "$ref..$REMOTE/main")
    if [ "$(git rev-list --count "$REMOTE/main..$ref")" = 0 ]; then
        printf '%2d/%d  %-34s %s  already in main, nothing to merge\n' "$n" "$N" "$b" "$sha"
        SKIPPED="$SKIPPED$b $sha already-in-main
"
        continue
    fi
    if git merge --no-ff --no-edit -q "$ref" >/dev/null 2>&1; then
        printf '%2d/%d  %-34s %s  merged   (was %s behind main)\n' "$n" "$N" "$b" "$sha" "$behind"
        MERGED="$MERGED$b $sha behind=$behind
"
    elif [ -z "$(git diff --name-only --diff-filter=U)" ] && [ -e .git/MERGE_HEAD ]; then
        # the merge conflicted, and rerere replayed a stored resolution for
        # every conflicted path.  Nothing is left unmerged, so commit it.
        git commit --no-edit -q
        printf '%2d/%d  %-34s %s  merged   (rerere replayed a stored resolution)\n' "$n" "$N" "$b" "$sha"
        MERGED="$MERGED$b $sha rerere-replay
"
    else
        files=$(git diff --name-only --diff-filter=U | tr '\n' ' ')
        [ -n "$files" ] || files="(no unmerged paths -- merge failed for another reason)"
        printf '%2d/%d  %-34s %s  CONFLICT: %s\n' "$n" "$N" "$b" "$sha" "$files"
        git merge --abort 2>/dev/null
        SKIPPED="$SKIPPED$b $sha CONFLICT
"
        CONFLICTS="$CONFLICTS$b  $files
"
        if [ "$STOP_FIRST" = 1 ]; then
            echo "== stopping at the first conflict (-1)"
            break
        fi
    fi
done

# ---------------------------------------------------------------- patches
# rerere replays a resolution for a CONFLICTED hunk.  It cannot fix a clean
# merge that is nonetheless broken -- two PRs adding the same declaration in
# DIFFERENT places merge without a conflict and do not compile.  #64 and #82 do
# exactly that with setBeamline() and mBeamlineDxDz/DyDz.  So the bench needs a
# small post-merge patch, and it is kept in the tree rather than in somebody's
# head.  Each patch is a standing BUG REPORT against a pair of PRs: when the
# duplication is fixed upstream the patch stops applying, which is the signal
# to delete it.
PATCHED=""; PATCH_FAILED=""
[ -n "$PATCHDIR" ] || PATCHDIR="$TOP/script/integrate_patches"
if [ "$NO_PATCHES" = 0 ] && [ -d "$PATCHDIR" ]; then
    for pf in "$PATCHDIR"/*.diff; do
        [ -e "$pf" ] || continue
        bn=$(basename "$pf")
        if git apply --index "$pf" 2>/dev/null; then
            echo "patch  $bn  applied"
            PATCHED="$PATCHED$bn
"
        else
            echo "patch  $bn  DID NOT APPLY -- if the PRs were fixed upstream, delete it"
            PATCH_FAILED="$PATCH_FAILED$bn
"
        fi
    done
    if [ -n "$PATCHED" ]; then
        git commit -q -m "integration patches applied by script/integrate.sh

$(printf '%s' "$PATCHED")
These are NOT fixes to keep. Each one works around a pair of open PRs that
merge cleanly and do not compile. See script/integrate_patches/." || true
    fi
fi

# ------------------------------------------------- did a skip land anyway?
# A branch that was skipped can still be IN the tree: if a later branch is
# stacked on it, merging the descendant brings the ancestor's commits along.
# Without this check the receipt would under-report what is being measured.
SNEAKED=""
if [ -n "$SKIPPED" ]; then
    while read -r line; do
        [ -n "$line" ] || continue
        sb=${line%% *}
        if git merge-base --is-ancestor "refs/remotes/$REMOTE/$sb" HEAD 2>/dev/null; then
            SNEAKED="$SNEAKED$sb  its tip IS an ancestor of HEAD -- a stacked descendant brought it in
"
        fi
    done <<SNEAK_EOF
$SKIPPED
SNEAK_EOF
fi

# ---------------------------------------------------------------- receipt
NMERGED=$(printf '%s' "$MERGED" | grep -c . )
NSKIP=$(printf '%s' "$SKIPPED" | grep -c . )
NMISS=$(printf '%s' "$MISSING" | grep -c . )

PKGS=$(git diff --name-only "$REMOTE/main..HEAD" \
       | awk -F/ '$1=="StRoot"&&NF>2{print $1"/"$2; next}
                  $1=="StarVMC"&&NF>2{print $1"/"$2; next}
                  {print $1}' \
       | sort -u | tr '\n' ' ')

{
  echo "INTEGRATION.txt -- what this bench is made of"
  echo "written by script/integrate.sh"
  echo
  echo "when      $(date '+%Y-%m-%d %H:%M:%S %Z')"
  echo "where     $(hostname):$TOP"
  echo "branch    $BRANCH   (no upstream, by design -- NEVER push this)"
  echo "base      $REMOTE/main = $BASE"
  echo "list      $LIST"
  echo "refs      $FETCH_NOTE"
  echo "result    $NMERGED merged, $NSKIP skipped, $NMISS missing, out of $N listed"
  echo
  echo "MERGED, in order"
  printf '%s' "$MERGED" | sed 's/^/  /'
  if [ "$NSKIP" != 0 ]; then
    echo
    echo "SKIPPED -- NOT in this bench, so do not measure them here"
    printf '%s' "$SKIPPED" | sed 's/^/  /'
  fi
  if [ -n "$SNEAKED" ]; then
    echo
    echo "SKIPPED BUT PRESENT ANYWAY -- a later branch is stacked on these, so"
    echo "their commits came in with the descendant.  The CONFLICT above was"
    echo "real, but the content is in the tree and is being measured."
    printf '%s' "$SNEAKED" | sed 's/^/  /'
  fi
  if [ -n "$CONFLICTS" ]; then
    echo
    echo "CONFLICTS -- each is a real cross-PR collision, against the state"
    echo "built by every branch ABOVE it in the list"
    printf '%s' "$CONFLICTS" | sed 's/^/  /'
  fi
  if [ "$NMISS" != 0 ]; then
    echo
    echo "LISTED BUT NOT ON THE REMOTE -- merged and deleted, or never pushed"
    printf '%s' "$MISSING" | sed 's/^/  /'
  fi
  if [ -n "$PATCHED" ] || [ -n "$PATCH_FAILED" ]; then
    echo
    echo "POST-MERGE PATCHES from $PATCHDIR"
    [ -n "$PATCHED" ] && { echo "  applied:"; printf '%s' "$PATCHED" | sed 's/^/    /'; }
    [ -n "$PATCH_FAILED" ] && { echo "  DID NOT APPLY (upstream may be fixed -- delete them):";
                                printf '%s' "$PATCH_FAILED" | sed 's/^/    /'; }
  fi
  echo
  echo "PACKAGES TOUCHED vs main -- these are what to cons, and nothing else"
  echo "  $PKGS"
  echo
  echo "HOUSE RULES FOR THIS TREE"
  echo "  * never push this branch, and never commit original work here -- it is"
  echo "    rebuilt from scratch by re-running the script"
  echo "  * cons +Package only.  A bare cons in a full checkout installs a local"
  echo "    root4star that shadows \$STAR's for anyone standing in this tree; if"
  echo "    it happens, delete .\$STAR_HOST_SYS/bin/root4star and rehash"
  echo "  * on gpfs, which has a 540-day retention fuse: nothing here may ever"
  echo "    be the only copy of anything"
} > INTEGRATION.txt

echo
[ -n "$SNEAKED" ] && { echo "== skipped but present via a stacked descendant:";
                        printf '%s' "$SNEAKED" | sed 's/^/     /'; }
echo "== $NMERGED merged, $NSKIP skipped, $NMISS missing, of $N listed"
echo "== packages to build: $PKGS"
echo "== receipt: $TOP/INTEGRATION.txt"
