#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
# shellcheck source=../scripts/comphy-patch-contract.sh
. "$ROOT/scripts/comphy-patch-contract.sh"

fail() {
  printf 'FAIL: %s\n' "$*" >&2
  exit 1
}

pass() {
  printf 'ok %s\n' "$*"
}

selected_patches() {
  local apply_local="${1:-false}"
  local apply_comphy="${2:-false}"
  local patch_file patch_name
  for patch_file in "$ROOT"/patches/*.patch; do
    patch_name="$(basename "$patch_file")"
    if comphy_patch_skip_reason "$patch_name" "$apply_local" "$apply_comphy" >/dev/null; then
      continue
    fi
    printf '%s\n' "$patch_name"
  done
}

release_patches() {
  local platform="$1"
  local patch_file patch_name
  for patch_file in "$ROOT"/patches/*.patch; do
    patch_name="$(basename "$patch_file")"
    if comphy_release_include_patch "$platform" "$patch_name"; then
      printf '%s\n' "$patch_name"
    fi
  done
}

assert_contains() {
  local haystack="$1"
  local needle="$2"
  printf '%s\n' "$haystack" | grep -Fxq "$needle" || fail "expected '$needle' in selection"
}

assert_missing() {
  local haystack="$1"
  local needle="$2"
  if printf '%s\n' "$haystack" | grep -Fxq "$needle"; then
    fail "did not expect '$needle' in selection"
  fi
}

default_sel="$(selected_patches false false)"
assert_missing "$default_sel" "2026-01-06-local-bview.patch"
assert_missing "$default_sel" "2026-08-14-comphy-bview.patch"
if [[ "${OSTYPE:-}" == darwin* ]]; then
  assert_contains "$default_sel" "2025-11-03-macos-mman-compatibility.patch"
fi
pass "default patch selection excludes both optional bview patches"

local_sel="$(selected_patches true false)"
assert_contains "$local_sel" "2026-01-06-local-bview.patch"
assert_missing "$local_sel" "2026-08-14-comphy-bview.patch"
pass "default plus --local-bview selects only local-bview"

comphy_sel="$(selected_patches false true)"
assert_contains "$comphy_sel" "2026-08-14-comphy-bview.patch"
assert_missing "$comphy_sel" "2026-01-06-local-bview.patch"
pass "default plus --comphy-bview selects only comphy-bview"

if comphy_require_exclusive_bview_flags true true >/dev/null 2>&1; then
  fail "both optional flags should fail"
fi
pass "passing both optional flags fails early"

for installer in \
  reset_install_basilisk.sh \
  reset_install_basilisk-darcs.sh \
  reset_install_basilisk-no-darcs.sh \
  reset_install_basilisk-no-darcs-no-git.sh \
  reset_install_basilisk-ref-locked.sh
do
  output="$(set +e; "$ROOT/$installer" --local-bview --comphy-bview 2>&1; echo EXIT:$?)"
  printf '%s\n' "$output" | grep -q 'mutually exclusive' || fail "$installer did not report mutual exclusion"
  printf '%s\n' "$output" | grep -q 'EXIT:1' || fail "$installer did not fail when both optional flags were set"
  pass "$installer rejects both optional flags"
done

standalone="$(mktemp -d "${TMPDIR:-/tmp}/comphy-standalone-installer.XXXXXX")"
packaging="$(mktemp -d "${TMPDIR:-/tmp}/comphy-release-packaging.XXXXXX")"
trap 'rm -rf "$packaging" "$standalone"' EXIT
contract_functions="$(sed -n '/^comphy_require_exclusive_bview_flags() {$/,$p' "$ROOT/scripts/comphy-patch-contract.sh")"
for installer in \
  reset_install_basilisk.sh \
  reset_install_basilisk-darcs.sh \
  reset_install_basilisk-no-darcs.sh \
  reset_install_basilisk-no-darcs-no-git.sh
do
  # The embedded fallback must stay byte-identical to the shared contract.
  embedded="$(sed -n '/^# >>> embedded comphy-patch-contract/,/^# <<< embedded comphy-patch-contract/p' "$ROOT/$installer" | sed '1d;$d')"
  [[ -n "$embedded" ]] || fail "$installer has no embedded patch contract"
  [[ "$embedded" == "$contract_functions" ]] || fail "$installer embedded contract drifted from scripts/comphy-patch-contract.sh"

  # A standalone download (no scripts/ directory) must still load the contract.
  cp "$ROOT/$installer" "$standalone/"
  output="$(set +e; "$standalone/$installer" --local-bview --comphy-bview 2>&1; echo EXIT:$?)"
  if printf '%s\n' "$output" | grep -q 'comphy-patch-contract.sh'; then
    fail "$installer still requires scripts/comphy-patch-contract.sh when standalone"
  fi
  printf '%s\n' "$output" | grep -q 'mutually exclusive' || fail "standalone $installer did not apply the contract"
  printf '%s\n' "$output" | grep -q 'EXIT:1' || fail "standalone $installer did not reject both optional flags"
  pass "$installer is self-contained and its embedded contract matches the shared file"
done
help_output="$(set +e; "$standalone/reset_install_basilisk.sh" --help 2>&1; echo EXIT:$?)"
printf '%s\n' "$help_output" | grep -q 'Usage:' || fail "main installer --help failed without the shared contract"
printf '%s\n' "$help_output" | grep -q 'EXIT:0' || fail "main installer --help did not succeed without the shared contract"
pass "main installer --help works without the shared contract"

# `ls dir/*.patch | sort` exits non-zero on an empty patches/ directory and
# aborts any installer running under `set -o pipefail`.
for installer in "$ROOT"/reset_install_basilisk*.sh; do
  if grep -nE 'ls [^|]*\*\.patch[^|]*\|[[:space:]]*sort' "$installer"; then
    fail "$(basename "$installer") lists patches with ls | sort"
  fi
done
pass "installers enumerate patches without ls | sort"

# The embedded fallback must actually load when scripts/ is absent: source each
# installer's preamble (through the end of the embedded block) from an empty
# directory and call the skip function it defines.
empty_dir="$(mktemp -d "${TMPDIR:-/tmp}/comphy-no-contract.XXXXXX")"
for installer in \
  reset_install_basilisk.sh \
  reset_install_basilisk-darcs.sh \
  reset_install_basilisk-no-darcs.sh \
  reset_install_basilisk-no-darcs-no-git.sh
do
  preamble="$empty_dir/$installer.preamble"
  { sed -n '1,/^# <<< embedded comphy-patch-contract/p' "$ROOT/$installer"; echo fi; } > "$preamble"
  # Load it with the installer's own shell (the darcs variant is a zsh script).
  shell="$(head -n 1 "$ROOT/$installer" | sed -n 's|^#!\(/usr/bin/env \)\{0,1\}||p')"
  reason="$(cd "$empty_dir" && "${shell:-bash}" -c '
    . "$1"
    [[ -z "${COMPHY_PATCH_CONTRACT_SOURCED:-}" ]] || { echo "shared contract was sourced"; exit 1; }
    comphy_patch_skip_reason 2026-01-06-local-bview.patch false false
  ' sh "$preamble")" || fail "$installer fallback did not load: $reason"
  [[ "$reason" == "use --local-bview to apply" ]] || fail "$installer fallback gave '$reason'"
  pass "$installer loads its embedded contract without scripts/"
done
rm -rf "$empty_dir"

# write_lock_stamp must tolerate an empty patches/ directory (release tarballs
# for linux ship one) and follow a symlinked patches/ directory.
stamp_dir="$(mktemp -d "${TMPDIR:-/tmp}/comphy-lock-stamp.XXXXXX")"
sed -n '/^write_lock_stamp() {$/,/^}$/p' "$ROOT/reset_install_basilisk.sh" > "$stamp_dir/fn.sh"
[[ -s "$stamp_dir/fn.sh" ]] || fail "could not extract write_lock_stamp"
mkdir "$stamp_dir/empty" "$stamp_dir/real"
touch "$stamp_dir/real/2026-01-01-ordinary.patch" "$stamp_dir/real/2026-01-06-local-bview.patch"
ln -s "$stamp_dir/real" "$stamp_dir/linked"
mkdir "$stamp_dir/dangling"
ln -s "$stamp_dir/missing.patch" "$stamp_dir/dangling/2026-02-02-gone.patch"
# Editor lock/backup entries are hidden and must be ignored, as the old glob did.
ln -s "user@host.1234" "$stamp_dir/dangling/.#2026-02-02-gone.patch"
touch "$stamp_dir/real/.2026-01-01-ordinary.patch"
(
  # Installer shell options (no nounset: bash 3.2 treats an empty array as unbound).
  set -eo pipefail
  . "$ROOT/scripts/comphy-patch-contract.sh"
  . "$stamp_dir/fn.sh"
  write_lock_stamp "$stamp_dir/empty.lock" v-test "$stamp_dir/empty" false false
  write_lock_stamp "$stamp_dir/linked.lock" v-test "$stamp_dir/linked" false false
  write_lock_stamp "$stamp_dir/dangling.lock" v-test "$stamp_dir/dangling" false false
) || fail "write_lock_stamp failed on an empty or symlinked patches directory"
grep -qx 'patches_applied=' "$stamp_dir/empty.lock" || fail "empty patches dir should apply nothing"
grep -qx 'patches_applied=2026-01-01-ordinary.patch' "$stamp_dir/linked.lock" || fail "symlinked patches dir was not scanned"
grep -qx 'patches_skipped=2026-01-06-local-bview.patch' "$stamp_dir/linked.lock" || fail "optional patch was not skipped"
grep -qx 'patches_applied=2026-02-02-gone.patch' "$stamp_dir/dangling.lock" || fail "dangling patch link was silently dropped"
rm -rf "$stamp_dir"
pass "write_lock_stamp handles empty, symlinked and dangling-link patches directories"

# A failed patch step removes the unpatched tree so a plain retry reinstalls.
for installer in \
  reset_install_basilisk.sh \
  reset_install_basilisk-darcs.sh \
  reset_install_basilisk-no-darcs.sh \
  reset_install_basilisk-no-darcs-no-git.sh
do
  # Each fatal "Failed to apply ... patches" exit must be followed by the cleanup.
  sites="$(grep -cE 'Error: Failed to apply (comphy-lab )?patches' "$ROOT/$installer" || true)"
  cleanups="$(grep -A1 -E 'Error: Failed to apply (comphy-lab )?patches' "$ROOT/$installer" | grep -c 'rm -rf "$BASILISK_DIR"  # unpatched tree' || true)"
  [[ "$sites" -ge 1 && "$cleanups" -eq "$sites" ]] || fail "$installer does not discard an unpatched tree on patch failure ($cleanups of $sites)"
done
pass "installers discard the unpatched tree when patching fails"

for platform in mac linux; do
  packaged="$(release_patches "$platform")"
  assert_missing "$packaged" "2026-01-06-local-bview.patch"
  assert_missing "$packaged" "2026-08-14-comphy-bview.patch"
done
assert_contains "$(release_patches mac)" "2025-11-03-macos-mman-compatibility.patch"
assert_missing "$(release_patches linux)" "2025-11-03-macos-mman-compatibility.patch"
pass "default release tarball selection excludes both optional bview patches"

for platform in mac linux; do
  dest="$packaging/$platform"
  mkdir -p "$dest"
  for patch_file in "$ROOT"/patches/*.patch; do
    patch_name="$(basename "$patch_file")"
    if comphy_release_include_patch "$platform" "$patch_name"; then
      cp "$patch_file" "$dest/"
    fi
  done
  [[ ! -e "$dest/2026-01-06-local-bview.patch" ]] || fail "$platform tarball staged local-bview"
  [[ ! -e "$dest/2026-08-14-comphy-bview.patch" ]] || fail "$platform tarball staged comphy-bview"
  if [[ "$platform" == linux ]]; then
    [[ ! -e "$dest/2025-11-03-macos-mman-compatibility.patch" ]] || fail "linux tarball staged macos patch"
    [[ "$(ls -A "$dest")" == "2026-11-23-restore-field-name-bounds.patch" ]] \
      || fail "linux default tarball should stage only the restore bounds patch"
  else
    [[ -f "$dest/2025-11-03-macos-mman-compatibility.patch" ]] || fail "mac tarball missing macos patch"
    [[ -f "$dest/2026-11-23-restore-field-name-bounds.patch" ]] || fail "mac tarball missing restore bounds patch"
  fi
  pass "$platform release staging copies only the default platform patches"
done
