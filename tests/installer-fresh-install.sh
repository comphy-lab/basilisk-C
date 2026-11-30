#!/usr/bin/env bash
# Install Basilisk from a release ref with one of the ref-locked installers and
# check the result.
#
# Usage: tests/installer-fresh-install.sh <ref-locked|unified-mode4> <ref> <checkout|standalone>
#
#   checkout    run the installer in a copy of this checkout (scripts/ present)
#   standalone  run a lone copy of the installer in an empty directory, as the
#               docs generators and `curl -O` users do (no scripts/, no patches/)
#
# Downloads the release tarball and builds Basilisk; takes a few minutes.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
installer_kind="${1:?installer kind}"
ref="${2:?release ref}"
layout="${3:?layout}"

case "$installer_kind" in
  ref-locked)
    installer=reset_install_basilisk-ref-locked.sh
    args=(--ref="$ref" --hard)
    ;;
  unified-mode4)
    installer=reset_install_basilisk.sh
    args=(--mode=4 --ref="$ref" --hard)
    ;;
  *)
    echo "unknown installer kind: $installer_kind" >&2
    exit 2
    ;;
esac

work="$(mktemp -d "${TMPDIR:-/tmp}/basilisk-fresh-install.XXXXXX")"
trap 'rm -rf "$work"' EXIT

case "$layout" in
  checkout)
    cp "$ROOT/$installer" "$work/"
    cp -R "$ROOT/scripts" "$work/scripts"
    cp -R "$ROOT/patches" "$work/patches"
    ;;
  standalone)
    cp "$ROOT/$installer" "$work/"
    ;;
  *)
    echo "unknown layout: $layout" >&2
    exit 2
    ;;
esac

echo "== $installer ${args[*]} ($layout)"
(cd "$work" && ./"$installer" "${args[@]}" </dev/null)

lock="$work/basilisk/.comphy-lock"
[[ -f "$lock" ]] || { echo "FAIL: missing $lock" >&2; exit 1; }
grep -qx "ref=$ref" "$lock" || { echo "FAIL: $lock does not record ref=$ref" >&2; cat "$lock" >&2; exit 1; }
[[ -x "$work/basilisk/src/qcc" ]] || { echo "FAIL: qcc was not built" >&2; exit 1; }
[[ -x "$work/basilisk/src/darcsit/literate-c" ]] || { echo "FAIL: literate-c missing" >&2; exit 1; }
(
  set +u
  # shellcheck disable=SC1091
  . "$work/.project_config"
  qcc --version >/dev/null
)
echo "ok $installer $ref ($layout)"
