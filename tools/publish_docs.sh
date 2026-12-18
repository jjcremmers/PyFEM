#!/usr/bin/env bash
#==============================================================================
# publish_docs.sh — publish the PyFEM manual (HTML) on jjcremmers.github.io
#
# Publishes the Sphinx manual into the repository of the personal website,
# under a "pyfem/" folder:
#
#   pyfem/latest/       the manual of the newest commit on main; overwritten
#                       on every call (CI runs this on every push to main)
#   pyfem/<version>/    a permanent manual per release, e.g. pyfem/2026.12/
#   pyfem/index.html    a landing page linking Latest and every release
#
# Usage:
#
#   tools/publish_docs.sh latest
#       Refresh pyfem/latest/ and the landing page.
#
#   tools/publish_docs.sh release [<version>]
#       Refresh pyfem/latest/, add the permanent pyfem/<version>/ and update
#       the landing page. <version> defaults to pyfem.__version__.
#       Normally called by make_release.sh.
#
# The script commits and pushes the website repository. The website's own
# deploy workflow copies pyfem/ unchanged into the published site.
#
# Environment overrides:
#   PAGES_REPO    local clone of the website repo (default: ~/Git/jjcremmers.github.io)
#   PAGES_REMOTE  remote to push to                (default: origin)
#   PAGES_BRANCH  branch to publish on             (default: the clone's current branch)
#   PAGES_SUBDIR  folder inside the website repo   (default: pyfem)
#   MANUAL_HTML   built HTML manual                (default: <pyfem>/doc/_build/html)
#   NO_BUILD=1    do not build; require MANUAL_HTML to exist
#   NO_PUSH=1     commit locally but do not push (dry run)
#==============================================================================

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PAGES_REPO="${PAGES_REPO:-${HOME}/Git/jjcremmers.github.io}"
PAGES_REMOTE="${PAGES_REMOTE:-origin}"
PAGES_SUBDIR="${PAGES_SUBDIR:-pyfem}"
MANUAL_HTML="${MANUAL_HTML:-${ROOT_DIR}/doc/_build/html}"
NO_BUILD="${NO_BUILD:-0}"
NO_PUSH="${NO_PUSH:-0}"
SITE_URL="${SITE_URL:-https://jjcremmers.github.io}"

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
# 2. Prepare the website working copy
#------------------------------------------------------------------------------
[[ -d "${PAGES_REPO}/.git" ]] \
  || die "PAGES_REPO is not a git clone: ${PAGES_REPO}
Clone it first, e.g.:  git clone git@github.com:jjcremmers/jjcremmers.github.io.git ${PAGES_REPO}"

pages() { git -C "${PAGES_REPO}" "$@"; }

info "Updating website repo ${PAGES_REPO}"
BRANCH="${PAGES_BRANCH:-$(pages rev-parse --abbrev-ref HEAD)}"
pages checkout --quiet "${BRANCH}"

# The script may reset the clone to the remote when a concurrent publish
# conflicts, so it must not hold work of its own.
[[ -z "$(pages status --porcelain --untracked-files=no)" ]] \
  || die "the website repo has uncommitted changes; commit or stash them first"
if ! ((NO_PUSH)); then
  pages fetch --quiet "${PAGES_REMOTE}" "${BRANCH}"
  [[ "$(pages rev-list --count FETCH_HEAD..HEAD)" == 0 ]] \
    || die "the website repo has unpushed commits on ${BRANCH}; push them first"
  pages merge --quiet --ff-only FETCH_HEAD
fi

DEST="${PAGES_REPO}/${PAGES_SUBDIR}"

if [[ "${MODE}" == release ]]; then
  MSG="Publish PyFEM manual ${VERSION} (release + latest)"
else
  MSG="Publish PyFEM manual (latest, ${COMMIT}, ${TODAY})"
fi

#------------------------------------------------------------------------------
# 3. Copy the manual into latest/ (always) and <version>/ (release only)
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
  local latest_commit latest_date v releases
  read -r latest_commit latest_date < "${DEST}/latest/.commit"
  mapfile -t releases < <(find "${DEST}" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' \
                           | grep -E '^[0-9]{4}\.[0-9]{1,2}(\.[0-9]+)?$' | sort -rV)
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
  body { font-family: system-ui, sans-serif; max-width: 42rem; margin: 3rem auto;
         padding: 0 1rem; line-height: 1.5; }
  h1 { font-size: 1.6rem; } h2 { font-size: 1.2rem; }
  li { margin: .3rem 0; } code { font-size: .95em; }
  .muted { color: #666; font-size: .9rem; }
  .logo { height: 4rem; }
</style>
</head>
<body>
<p><img class="logo" src="latest/_static/pyfem_logo.png" alt="PyFEM logo"></p>
<h1>PyFEM Documentation</h1>
<p>PyFEM is the open-source finite element code that accompanies the book
<em>Non-Linear Finite Element Analysis of Solids and Structures</em>
(R. de Borst, M.A. Crisfield, J.J.C. Remmers and C.V. Verhoosel, Wiley, 2012).
The manual covers installation, the input files, every element, material,
solver and output module, and the implementation of each of them.</p>
<h2>Manuals</h2>
<ul>
HTML
    echo "<li><a href=\"latest/\">Latest</a> <span class=\"muted\">(main branch, commit <code>${latest_commit}</code>, ${latest_date})</span></li>"
    for v in "${releases[@]}"; do
      echo "<li><a href=\"${v}/\">${v}</a></li>"
    done
    cat <<HTML
</ul>
<h2>Links</h2>
<ul>
<li><a href="https://github.com/jjcremmers/PyFEM">Source code on GitHub</a></li>
<li><a href="https://github.com/jjcremmers/PyFEM/releases">Releases</a></li>
<li><a href="/software/pyfem/">PyFEM project page</a></li>
</ul>
<p class="muted">Updated ${TODAY}.</p>
</body>
</html>
HTML
  } > "${DEST}/index.html"
}

# Steps 3 and 4 plus the commit. Returns 1 when nothing changed.
publish_tree() {
  mkdir -p "${DEST}"
  info "Publishing manual to ${PAGES_SUBDIR}/latest/"
  copy_html "${DEST}/latest"
  echo "${COMMIT} ${TODAY}" > "${DEST}/latest/.commit"
  if [[ "${MODE}" == release ]]; then
    info "Publishing permanent manual to ${PAGES_SUBDIR}/${VERSION}/"
    copy_html "${DEST}/${VERSION}"
  fi
  write_index
  pages add -A "${PAGES_SUBDIR}"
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
  # CI (latest) and make_release.sh may publish at the same time. On a
  # rejected push, rebase; if that conflicts (both rewrote latest/ or the
  # landing page), reset to the remote and publish again on top of it.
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
echo "  latest : ${SITE_URL}/${PAGES_SUBDIR}/latest/"
if [[ "${MODE}" == release ]]; then
  echo "  ${VERSION}: ${SITE_URL}/${PAGES_SUBDIR}/${VERSION}/"
fi
echo "  index  : ${SITE_URL}/${PAGES_SUBDIR}/"
