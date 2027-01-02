#!/usr/bin/env bash
#==============================================================================
# publish_docs.sh — publish the PyFEM manual (HTML) on GitHub Pages
#
# Publishes the Sphinx manual into a checkout of the gh-pages branch of
# PyFEM, which GitHub Pages serves at https://jjcremmers.github.io/PyFEM/:
#
#   latest/       the manual of the newest commit on main; overwritten on
#                 every push to main
#   develop/      the manual of the newest commit on develop; overwritten on
#                 every push to develop
#   <version>/    a permanent manual per release, e.g. 2026.12/
#   versions.json the list of versions, read by the versions page on the
#                 website (VERSIONS_URL), which shows Latest, Develop and
#                 every release
#   index.html    forwards to VERSIONS_URL
#
# The workflow .github/workflows/publish-docs.yml runs this script on every
# push to main (latest) and to develop (develop), and on every release tag
# (release <tag>).
#
# Usage:
#
#   tools/publish_docs.sh latest
#       Refresh latest/ and versions.json.
#
#   tools/publish_docs.sh develop
#       Refresh develop/ and versions.json.
#
#   tools/publish_docs.sh release [<version>]
#       Add the permanent <version>/ and refresh versions.json.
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
#                 single-manual layout); only latest/, develop/, release
#                 folders, index.html, .nojekyll and CNAME are kept
#   SITE_URL      URL of PAGES_REPO                     (default: https://jjcremmers.github.io/PyFEM)
#   VERSIONS_URL  the versions page on the website      (default: https://jorisremmers.com/pyfem/versions/)
#   MANUAL_HTML   built HTML manual                     (default: <pyfem>/doc/_build/html)
#   NO_BUILD=1    do not build; require MANUAL_HTML to exist
#   NO_PUSH=1     commit locally but do not push (dry run)
#   PDF_URL       download address of the PDF of this manual (made with
#                 tools/build_pdf.sh); listed in versions.json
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
VERSIONS_URL="${VERSIONS_URL:-https://jorisremmers.com/pyfem/versions/}"
PDF_URL="${PDF_URL:-}"

die()  { echo "error: $*" >&2; exit 1; }
info() { echo "==> $*"; }

code_version() {
  sed -n 's/^__version__ *= *"\([^"]*\)".*/\1/p' "${ROOT_DIR}/pyfem/__init__.py"
}

MODE="${1:-}"
case "${MODE}" in
  latest|develop) VERSION="" ;;
  release) VERSION="${2:-$(code_version)}" ;;
  -h|--help|"") sed -n '2,/^#====/{s/^# \{0,1\}//;/^====/d;p}' "${BASH_SOURCE[0]}"
                [[ -n "${MODE}" ]] && exit 0 || exit 1 ;;
  *) die "unknown mode '${MODE}' (use 'latest', 'develop' or 'release [<version>]')" ;;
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
    LABEL="${MODE}"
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
  MSG="Publish PyFEM manual (${MODE}, ${COMMIT}, ${TODAY})"
fi

#------------------------------------------------------------------------------
# 3. Copy the manual into latest/, develop/ or <version>/ (release)
#------------------------------------------------------------------------------
copy_html() {   # $1 = target directory
  rm -rf "$1"
  mkdir -p "$1"
  cp -a "${MANUAL_HTML}/." "$1/"
  rm -f "$1/.buildinfo"
}

#------------------------------------------------------------------------------
# 4. (Re)generate the list of versions: Latest, Develop and every release
#------------------------------------------------------------------------------
write_index() {
  local v commit date pdf sep releases
  mapfile -t releases < <(find "${DEST}" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' \
                           | grep -E '^[0-9]{4}\.[0-9]{1,2}(\.[0-9]+)?$' | sort -rV)

  # stamp <dir> <tag>: sets commit and date from <dir>/.commit, and pdf from
  # <dir>/.pdf; for a release published before .commit was written, the date
  # falls back to the date of its tag.
  stamp() {
    commit="" date="" pdf=""
    [[ -f "$1/.pdf" ]] && read -r pdf < "$1/.pdf"
    if [[ -f "$1/.commit" ]]; then
      read -r commit date < "$1/.commit"
    elif [[ -n "$2" ]]; then
      date="$(git -C "${ROOT_DIR}" for-each-ref --format='%(creatordate:short)' \
                "refs/tags/$2" 2>/dev/null || true)"
    fi
  }

  # versions.json: read by the versions page on the website (VERSIONS_URL),
  # which draws a card for Latest, for Develop and for every release, newest
  # first. Develop is left out until it has been published once.
  {
    stamp "${DEST}/latest" ""
    echo '{'
    echo "  \"updated\": \"${TODAY}\","
    echo "  \"repository\": \"https://github.com/jjcremmers/PyFEM\","
    echo "  \"latest\": {\"path\": \"latest/\", \"commit\": \"${commit}\", \"date\": \"${date}\", \"pdf\": \"${pdf}\"},"
    if [[ -d "${DEST}/develop" ]]; then
      stamp "${DEST}/develop" ""
      echo "  \"develop\": {\"path\": \"develop/\", \"commit\": \"${commit}\", \"date\": \"${date}\", \"pdf\": \"${pdf}\"},"
    fi
    echo '  "releases": ['
    sep=""
    for v in "${releases[@]}"; do
      stamp "${DEST}/${v}" "${v}"
      printf '%s    {"version": "%s", "path": "%s/", "commit": "%s", "date": "%s", "pdf": "%s"}' \
             "${sep}" "${v}" "${v}" "${commit}" "${date}" "${pdf}"
      sep=$',\n'
    done
    [[ -z "${sep}" ]] || echo
    echo '  ]'
    echo '}'
  } > "${DEST}/versions.json"

  # index.html: the overview of all versions lives on the website; forward.
  cat > "${DEST}/index.html" <<HTML
<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>PyFEM Documentation</title>
<meta name="robots" content="noindex">
<link rel="canonical" href="${VERSIONS_URL}">
<meta http-equiv="refresh" content="0; url=${VERSIONS_URL}">
</head>
<body>
<p>All versions of the PyFEM manual are listed at
<a href="${VERSIONS_URL}">${VERSIONS_URL#https://}</a>.
The manual of the newest code is at <a href="latest/">latest/</a>.</p>
</body>
</html>
HTML
}

# Steps 3 and 4 plus the commit. Returns 1 when nothing changed.
publish_tree() {
  local e
  mkdir -p "${DEST}"
  if ((PRUNE)); then
    for e in "${DEST}"/* "${DEST}"/.[!.]*; do
      [[ -e "${e}" ]] || continue
      case "$(basename "${e}")" in
        latest|develop|index.html|versions.json|.nojekyll|CNAME|.git) ;;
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
    [[ -z "${PDF_URL}" ]] || echo "${PDF_URL}" > "${DEST}/${VERSION}/.pdf"
  else
    info "Publishing the manual to ${PAGES_SUBDIR}/${MODE}/"
    copy_html "${DEST}/${MODE}"
    echo "${COMMIT} ${TODAY}" > "${DEST}/${MODE}/.commit"
    [[ -z "${PDF_URL}" ]] || echo "${PDF_URL}" > "${DEST}/${MODE}/.pdf"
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
  # Two publishes (a push to main and one to develop) may overlap. On a
  # rejected push, rebase; if that conflicts (both rewrote versions.json),
  # reset to the remote and publish again on top of it.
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
  echo "  ${MODE}: ${BASE}/${MODE}/"
fi
echo "  list   : ${BASE}/versions.json (shown at ${VERSIONS_URL})"
