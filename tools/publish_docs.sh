#!/usr/bin/env bash
#==============================================================================
# publish_docs.sh — publish the PyFEM manual (HTML) on GitHub Pages
#
# Publishes the Sphinx manual into a checkout of the gh-pages branch of
# PyFEM, which GitHub Pages serves at https://jjcremmers.github.io/PyFEM/:
#
#   latest/       the manual of the newest commit on main; overwritten on
#                 every push to main
#   <version>/    a permanent manual per release, e.g. 2026.12/
#   index.html    a landing page linking Latest and every release
#
# The workflow .github/workflows/publish-docs.yml runs this script on every
# push to main (latest) and on every release tag (release <tag>).
#
# Usage:
#
#   tools/publish_docs.sh latest
#       Refresh latest/ and the landing page.
#
#   tools/publish_docs.sh release [<version>]
#       Add the permanent <version>/ and refresh the landing page.
#       <version> defaults to pyfem.__version__.
#
# The script commits and pushes the gh-pages checkout.
#
# Environment:
#   PAGES_REPO    checkout of the gh-pages branch (required), e.g. made with
#                 git worktree add ../PyFEM-gh-pages gh-pages
#   PAGES_REMOTE  remote to push to                     (default: origin)
#   PAGES_BRANCH  branch to publish on                  (default: the checkout's branch)
#   PAGES_SUBDIR  folder inside PAGES_REPO              (default: . , the root)
#   PRUNE=1       remove everything else from PAGES_SUBDIR (old files of the
#                 single-manual layout); only latest/, release folders,
#                 index.html, .nojekyll and CNAME are kept
#   SITE_URL      URL of PAGES_REPO                     (default: https://jjcremmers.github.io/PyFEM)
#   MANUAL_HTML   built HTML manual                     (default: <pyfem>/doc/_build/html)
#   NO_BUILD=1    do not build; require MANUAL_HTML to exist
#   NO_PUSH=1     commit locally but do not push (dry run)
#==============================================================================

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PAGES_REPO="${PAGES_REPO:-}"
PAGES_REMOTE="${PAGES_REMOTE:-origin}"
PAGES_SUBDIR="${PAGES_SUBDIR:-.}"
PRUNE="${PRUNE:-0}"
MANUAL_HTML="${MANUAL_HTML:-${ROOT_DIR}/doc/_build/html}"
NO_BUILD="${NO_BUILD:-0}"
NO_PUSH="${NO_PUSH:-0}"
SITE_URL="${SITE_URL:-https://jjcremmers.github.io/PyFEM}"

die()  { echo "error: $*" >&2; exit 1; }
info() { echo "==> $*"; }

code_version() {
  sed -n 's/^__version__ *= *"\([^"]*\)".*/\1/p' "${ROOT_DIR}/pyfem/__init__.py"
}

MODE="${1:-}"
case "${MODE}" in
  latest)  VERSION="" ;;
  release) VERSION="${2:-$(code_version)}" ;;
  -h|--help|"") sed -n '2,/^#====/{s/^# \{0,1\}//;/^====/d;p}' "${BASH_SOURCE[0]}"
                [[ -n "${MODE}" ]] && exit 0 || exit 1 ;;
  *) die "unknown mode '${MODE}' (use 'latest' or 'release [<version>]')" ;;
esac

if [[ "${MODE}" == release ]]; then
  [[ "${VERSION}" =~ ^[0-9]{4}\.[0-9]{1,2}(\.[0-9]+)?$ ]] \
    || die "version '${VERSION}' is not of the form YYYY.MM[.patch]"
fi

COMMIT="$(git -C "${ROOT_DIR}" rev-parse --short HEAD 2>/dev/null || echo unknown)"
TODAY="$(date +%Y-%m-%d)"

#------------------------------------------------------------------------------
# 1. Build (or locate) the HTML manual
#------------------------------------------------------------------------------
if ((NO_BUILD)); then
  [[ -f "${MANUAL_HTML}/index.html" ]] \
    || die "manual not found at ${MANUAL_HTML} (unset NO_BUILD to build it)"
else
  if [[ "${MODE}" == release ]]; then
    LABEL="${VERSION}"
  else
    LABEL="latest"
  fi
  info "Building the PyFEM manual (HTML, '${LABEL}')"
  # The API pages in doc/_api are generated, not committed.
  make -C "${ROOT_DIR}/doc" apidoc
  rm -rf "${MANUAL_HTML}"
  make -C "${ROOT_DIR}/doc" html \
       SPHINXOPTS="-E -D version=${LABEL} -D release=${LABEL}"
fi
[[ -f "${MANUAL_HTML}/index.html" ]] || die "no index.html in ${MANUAL_HTML}"

#------------------------------------------------------------------------------
# 2. Prepare the gh-pages checkout
#------------------------------------------------------------------------------
[[ -n "${PAGES_REPO}" ]] \
  || die "set PAGES_REPO to a checkout of the gh-pages branch, e.g. after
  git worktree add ../PyFEM-gh-pages gh-pages"
[[ -e "${PAGES_REPO}/.git" ]] || die "PAGES_REPO is not a git checkout: ${PAGES_REPO}"

pages() { git -C "${PAGES_REPO}" "$@"; }

info "Updating gh-pages checkout ${PAGES_REPO}"
BRANCH="${PAGES_BRANCH:-$(pages rev-parse --abbrev-ref HEAD)}"
pages checkout --quiet "${BRANCH}"

# The script may reset the clone to the remote when a concurrent publish
# conflicts, so it must not hold work of its own.
[[ -z "$(pages status --porcelain --untracked-files=no)" ]] \
  || die "the gh-pages checkout has uncommitted changes; commit or stash them first"
if ! ((NO_PUSH)); then
  pages fetch --quiet "${PAGES_REMOTE}" "${BRANCH}"
  [[ "$(pages rev-list --count FETCH_HEAD..HEAD)" == 0 ]] \
    || die "the gh-pages checkout has unpushed commits on ${BRANCH}; push them first"
  pages merge --quiet --ff-only FETCH_HEAD
fi

DEST="${PAGES_REPO}/${PAGES_SUBDIR}"

if [[ "${MODE}" == release ]]; then
  MSG="Publish PyFEM manual ${VERSION}"
else
  MSG="Publish PyFEM manual (latest, ${COMMIT}, ${TODAY})"
fi

#------------------------------------------------------------------------------
# 3. Copy the manual into latest/ (latest) or <version>/ (release)
#------------------------------------------------------------------------------
copy_html() {   # $1 = target directory
  rm -rf "$1"
  mkdir -p "$1"
  cp -a "${MANUAL_HTML}/." "$1/"
  rm -f "$1/.buildinfo"
}

#------------------------------------------------------------------------------
# 4. (Re)generate the landing page listing Latest and every release
#------------------------------------------------------------------------------
write_index() {
  local repo_url="https://github.com/jjcremmers/PyFEM" v commit date releases
  mapfile -t releases < <(find "${DEST}" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' \
                           | grep -E '^[0-9]{4}\.[0-9]{1,2}(\.[0-9]+)?$' | sort -rV)

  # stamp <dir> <tag>: sets commit and date from <dir>/.commit; for a release
  # published before .commit was written, falls back to the date of its tag.
  stamp() {
    commit="" date=""
    if [[ -f "$1/.commit" ]]; then
      read -r commit date < "$1/.commit"
    elif [[ -n "$2" ]]; then
      date="$(git -C "${ROOT_DIR}" for-each-ref --format='%(creatordate:short)' \
                "refs/tags/$2" 2>/dev/null || true)"
    fi
  }

  {
    cat <<'HTML'
<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>PyFEM Documentation</title>
<link rel="icon" href="latest/_static/pyfem.ico">
<style>
  body { font-family: system-ui, -apple-system, "Segoe UI", sans-serif; max-width: 46rem;
         margin: 2.5rem auto; padding: 0 1rem; line-height: 1.5; color: #222; }
  a { color: #0a6ebd; } a:visited { color: #5b3a8c; }
  .logo { display: block; width: 260px; max-width: 70%; height: auto; margin: 0 0 1rem; }
  h1 { font-size: 1.6rem; margin: .5rem 0; }
  h2 { font-size: 1.2rem; margin-top: 2.2rem; border-bottom: 1px solid #ddd; padding-bottom: .3rem; }
  h3 { font-size: 1.15rem; margin: 0; }
  .head { display: flex; justify-content: space-between; align-items: center;
          gap: .8rem; margin-bottom: .3rem; }
  .pill { font-size: .72rem; text-transform: uppercase; letter-spacing: .1em;
          border-radius: 999px; padding: .2rem .65rem; white-space: nowrap; }
  .pill-blue   { background: rgba(10, 134, 240, .14); color: #075fae; }
  .pill-green  { background: rgba(61, 170, 53, .16);  color: #2a7a24; }
  .pill-yellow { background: rgba(255, 200, 30, .28); color: #7a5a00; }
  .pill-grey   { background: rgba(0, 0, 0, .07);      color: #555; }
  .card { border: 1px solid #ddd; border-radius: 6px; padding: .8rem 1rem; margin: 1rem 0; }
  .card p { margin: .3rem 0; }
  .card.latest { border-left: 4px solid #0088f0; }
  pre { background: #f5f5f5; border-radius: 4px; padding: .5rem .7rem; margin: .5rem 0 0; overflow-x: auto; }
  pre code { user-select: all; font-size: .88rem; }
  .muted { color: #666; font-size: .9rem; }
  .book { display: flex; gap: 1rem; align-items: flex-start; }
  .book img { width: 90px; height: auto; border-radius: 2px; box-shadow: 1px 1px 5px rgba(0,0,0,.25); }
</style>
</head>
<body>
<img class="logo" src="latest/_static/pyfem_logo.png" alt="PyFEM">
<h1>PyFEM Documentation</h1>
HTML
    cat <<HTML
<p>PyFEM is an open-source finite element code in Python for teaching, research
and prototyping in computational solid mechanics. Each manual below covers
installation, the input files, every element, material, solver and output
module, and how each of them is implemented. The source code is on GitHub at
<a href="${repo_url}">${repo_url#https://}</a>.</p>

<h2>Latest version</h2>
HTML
    stamp "${DEST}/latest" ""
    echo '<div class="card latest">'
    echo '<div class="head"><h3>Latest</h3><span class="pill pill-blue">main branch</span></div>'
    echo '<p>The newest code. The manual is rebuilt on every change.</p>'
    if [[ -n "${commit}" ]]; then
      echo "<p class=\"muted\">Commit <a href=\"${repo_url}/commit/${commit}\"><code>${commit}</code></a>${date:+, ${date}}.</p>"
    fi
    echo "<p><a href=\"latest/\">Manual</a> &middot; <a href=\"${repo_url}/tree/main\">Browse code</a></p>"
    echo "<pre><code>git clone ${repo_url}.git</code></pre>"
    echo '</div>'

    echo '<h2>Releases</h2>'
    if ((${#releases[@]} == 0)); then
      echo '<p class="muted">No releases yet.</p>'
    else
      echo '<p class="muted">Each release keeps its own manual, matching the code of its tag.</p>'
      local first=1 month
      for v in "${releases[@]}"; do
        stamp "${DEST}/${v}" "${v}"
        # 2026.12 and 2026.12.1 -> "December 2026"
        month="$(LC_ALL=C date -d "$(cut -d. -f1-2 <<<"${v}" | tr . -)-01" '+%B %Y' 2>/dev/null || true)"
        echo '<div class="card">'
        if ((first)); then
          echo "<div class=\"head\"><h3>${v}</h3><span class=\"pill pill-green\">current release</span></div>"
        else
          echo "<div class=\"head\"><h3>${v}</h3><span class=\"pill pill-grey\">previous release</span></div>"
        fi
        first=0
        echo "<p>Stable release${month:+ of ${month}}${date:+ <span class=\"muted\">(published ${date})</span>}.</p>"
        echo "<p><a href=\"${v}/\">Manual</a> &middot; <a href=\"${repo_url}/releases/tag/${v}\">Release notes</a> &middot; <a href=\"${repo_url}/archive/refs/tags/${v}.zip\">Download (zip)</a></p>"
        echo "<pre><code>git clone -b ${v} ${repo_url}.git</code></pre>"
        echo '</div>'
      done
    fi
    cat <<HTML
<div class="card">
<div class="head"><h3>1.0</h3><span class="pill pill-yellow">book edition, 2012</span></div>
<p>The original version, as published with the book, kept unchanged for reference.</p>
<p><a href="${repo_url}/tree/main/v1">Code &amp; PDF manual</a> &middot; <a href="https://www.wiley.com/legacy/wileychi/deborst/material.html">Wiley companion site</a></p>
</div>
HTML

    echo '<h2>About the book</h2>'
    echo '<div class="card book">'
    if [[ -f "${DEST}/latest/_images/cover.jpg" ]]; then
      echo '<img src="latest/_images/cover.jpg" alt="Cover of Non-Linear Finite Element Analysis of Solids and Structures">'
    fi
    cat <<HTML
<div>
<p>PyFEM accompanies the textbook</p>
<p><strong><a href="https://www.wiley.com/en-us/Nonlinear+Finite+Element+Analysis+of+Solids+and+Structures%2C+2nd+Edition-p-9780470666449">Non-Linear Finite Element Analysis of Solids and Structures</a></strong><br>
R. de Borst, M.A. Crisfield, J.J.C. Remmers and C.V. Verhoosel<br>
John Wiley &amp; Sons, 2nd edition, 2012 &middot; ISBN 978-0-470-66644-9</p>
<p class="muted">The book gives the theory; PyFEM implements its methods and examples.</p>
</div>
</div>

<p class="muted">More about PyFEM on the <a href="https://jjcremmers.github.io/software/pyfem/">project page</a>. Page updated ${TODAY}.</p>
</body>
</html>
HTML
  } > "${DEST}/index.html"
}

# Steps 3 and 4 plus the commit. Returns 1 when nothing changed.
publish_tree() {
  local e
  mkdir -p "${DEST}"
  if ((PRUNE)); then
    for e in "${DEST}"/* "${DEST}"/.[!.]*; do
      [[ -e "${e}" ]] || continue
      case "$(basename "${e}")" in
        latest|index.html|.nojekyll|CNAME|.git) ;;
        *) [[ "$(basename "${e}")" =~ ^[0-9]{4}\.[0-9]{1,2}(\.[0-9]+)?$ ]] || rm -rf "${e}" ;;
      esac
    done
  fi
  # GitHub Pages runs Jekyll on a branch unless .nojekyll exists; Jekyll
  # would drop Sphinx's _static/ and _sources/ folders.
  touch "${PAGES_REPO}/.nojekyll"
  if [[ "${MODE}" == release ]]; then
    info "Publishing the manual to ${PAGES_SUBDIR}/${VERSION}/"
    copy_html "${DEST}/${VERSION}"
    echo "${COMMIT} ${TODAY}" > "${DEST}/${VERSION}/.commit"
  else
    info "Publishing the manual to ${PAGES_SUBDIR}/latest/"
    copy_html "${DEST}/latest"
    echo "${COMMIT} ${TODAY}" > "${DEST}/latest/.commit"
  fi
  write_index
  pages add -A "${PAGES_SUBDIR}" .nojekyll
  if pages diff --cached --quiet; then
    return 1
  fi
  pages commit --quiet -m "${MSG}"
}

if ! publish_tree; then
  info "No manual changes to publish."
  exit 0
fi

#------------------------------------------------------------------------------
# 5. Push
#------------------------------------------------------------------------------
if ((NO_PUSH)); then
  info "Committed locally (NO_PUSH=1); not pushing."
else
  # Two publishes (a push to main and a release tag) may overlap. On a
  # rejected push, rebase; if that conflicts (both rewrote the landing
  # page), reset to the remote and publish again on top of it.
  for attempt in 1 2 3 4 5; do
    pages push --quiet "${PAGES_REMOTE}" "HEAD:${BRANCH}" && break
    ((attempt < 5)) || die "push failed after ${attempt} attempts"
    info "Push rejected; updating from ${PAGES_REMOTE}/${BRANCH} and retrying"
    sleep $((attempt * 5))
    pages fetch --quiet "${PAGES_REMOTE}" "${BRANCH}"
    if ! pages rebase --quiet FETCH_HEAD; then
      pages rebase --abort
      pages reset --quiet --hard FETCH_HEAD
      if ! publish_tree; then
        info "The remote already holds this manual."
        break
      fi
    fi
  done
fi

echo
echo "Published: ${MSG}"
BASE="${SITE_URL}"
[[ "${PAGES_SUBDIR}" == "." ]] || BASE="${SITE_URL}/${PAGES_SUBDIR}"
if [[ "${MODE}" == release ]]; then
  echo "  ${VERSION}: ${BASE}/${VERSION}/"
else
  echo "  latest : ${BASE}/latest/"
fi
echo "  index  : ${BASE}/"
