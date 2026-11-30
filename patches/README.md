# Basilisk Patches

This directory contains patches maintained by comphy-lab that fix bugs or add features not yet available in upstream Basilisk. These patches are automatically applied by the installation scripts (`reset_install_basilisk*.sh`).

## Patch Naming Convention

Patches follow the format: `YYYY-MM-DD-descriptive-name.patch`

The date indicates when the patch was created. Patches are applied in alphabetical order (which corresponds to chronological order due to the naming convention).

## Patch Format

Each patch includes a metadata header followed by standard unified diff format:

```diff
# Patch: feature-description
# Author: Name <email@example.com>
# Date: YYYY-MM-DD
# Description: Brief description of what this patch does
#
# Optional longer explanation...
#
# Platform: All | macOS | Linux
# Files: list of modified files
#
diff -rN -u old-basilisk/path/to/file new-basilisk/path/to/file
--- old-basilisk/path/to/file    timestamp
+++ new-basilisk/path/to/file    timestamp
@@ -line,count +line,count @@
...
```

Lines starting with `#` are comments, ignored by `patch` and `darcs apply`. This format provides traceability while remaining compatible with standard patching tools.

## Available Patches

### 2025-11-03-macos-mman-compatibility.patch

**Platform:** macOS only
**Files modified:** `src/ast/std/sys/mman.h`
**Credit:** Peter Croxford (issue identification)

Fixes compilation errors on macOS related to memory mapping. The macOS SDK doesn't expose certain POSIX memory mapping constants and function declarations that Basilisk expects.

**What it fixes:**
- Defines `MAP_ANON` and `MAP_ANONYMOUS` constants for anonymous memory mapping
- Defines `POSIX_MADV_DONTNEED` and `MADV_DONTNEED` for memory advice
- Explicitly declares the `madvise()` function

**Symptoms without patch:**
```
error: use of undeclared identifier 'MAP_ANONYMOUS'
error: implicit declaration of function 'madvise'
```

---

### 2026-01-06-local-bview.patch

**Platform:** All
**Files modified:** `src/bview.c`, `src/display.h`
**Related:** [bview-local-client](https://github.com/comphy-lab/bview-local-client)

Optional, aesthetic/convenience patch: adds `bview --local` / `bview --local=PORT` so the URL printed by `bview` (and the `display.html` redirect) points at a locally-served JavaScript client (e.g., `bview-local-client`).

You can use `bview-local-client` **without** this patch: take the port from the URL `bview` prints and open the local client with `?ws://localhost:PORT` (see `Tips.md`).

**What it adds:**
- `--local` flag: Uses `localhost:8000` for the JavaScript client
- `--local=PORT` flag: Uses `localhost:PORT` for custom port configurations
- `display_set_js_base()` function for runtime URL override
- Port validation + a usage message on invalid `--local` arguments

**Usage:**
```shell
# Start local client server first
cd bview-local-client && ./deploy.sh

# Then run bview with --local
bview2D --local dump
bview3D --local=3000 dump
```

**Note:** The `--local` flag only changes where the JavaScript client is served from. The WebSocket connection always connects back to your local bview process.
`--local` hardcodes `localhost`; for viewing from another machine, use the manual URL approach and replace the base URL host with the correct IP/hostname.

**Upstream change (refreshed 2026-11-30):** upstream Basilisk replaced its
three.js client with gview on 2026-10-21. Stock `bview` now prints
`https://basilisk.fr/gview?localhost%20PORT` and takes `--debug` rather than
`-debug`. Without `--local` the patched binary prints exactly that. With
`--local` it still prints `<local client>?ws://localhost:PORT`. An unrecognised
`--local*` argument is now rejected instead of being ignored. With a
single-port `DISPLAY_RANGE`, the patched tree now records the bound port.
The printed URL and the `display.html` rewrite therefore use the real port
instead of 0; this also applies to stock binaries in that non-default
configuration. The patch has not
been tested against a browser client running the new protocol.

**Packaging note:** Our GitHub Release tarballs intentionally exclude this patch. To enable it during installation, pass `--local-bview` to the installer (including ref-locked installs where `--ref` is optional: omit for latest, provide to pin).

---

### 2026-08-14-comphy-bview.patch

**Platform:** All
**Files modified:** `src/display.h`, `src/Makefile`, `src/wsServer/src/ws.c`, `src/wsServer/include/ws.h`
**Related:** [bview-local-client](https://github.com/comphy-lab/bview-local-client)
**Mutually exclusive with:** `2026-01-06-local-bview.patch`

Adds two new binaries, `bview-comphy2D` and `bview-comphy3D`, built from the
same `src/bview.c` with `-DCOMPHY_BVIEW`. The stock `bview2D`, `bview3D` and
`bview2Dm` keep upstream behaviour, including their default URL. The one
exception is a non-default single-port `DISPLAY_RANGE`, where they now report
the bound port instead of 0.

**What it changes, in the new binaries only:**

- **Binds loopback by default.** Upstream defines `DISPLAY_HOST` in
  `src/display.h` and then never uses it, while wsServer hardcodes
  `INADDR_ANY`, so every bview server listens on every interface. The patch
  makes `DISPLAY_HOST` real and defaults it to `127.0.0.1`.

  This matters because the websocket protocol carries no authentication:
  `display_onmessage()` passes client text to `process_line()`, which
  interprets drawing commands inside the running solver. Any peer that can
  reach the port can drive that interpreter. Upstream's own documentation
  assumes an SSH tunnel — which implies a loopback listener — but the code
  never enforced it.

- **Runtime-overridable URLs.** Neither half of the printed URL is compiled
  in:

  | Variable | Meaning | Default |
  |---|---|---|
  | `BVIEW_CLIENT_URL` | where the javascript client is served from | `http://localhost:8000/three.js/editor/index.html` |
  | `BVIEW_WS_TEMPLATE` | websocket address; `{port}` expands to the bound port | `ws://<advertised host>:<port>` |
  | `BVIEW_BIND_HOST` | address to bind | `DISPLAY_HOST` (`127.0.0.1`) |

**Usage:**
```shell
# Purely local, matching bview-local-client's deploy.sh
bview-comphy2D dump

# Served elsewhere, e.g. behind a reverse proxy that terminates TLS
export BVIEW_CLIENT_URL='https://example.internal/three.js/editor/index.html'
export BVIEW_WS_TEMPLATE='wss://example.internal:{port}'
bview-comphy2D dump
```

**Listening on every interface** is a runtime choice, not a rebuild:
```shell
BVIEW_BIND_HOST=0.0.0.0 bview-comphy2D dump
```

Note that `qcc` strips quotes from `-D` arguments, so a compile-time
`-DDISPLAY_HOST='"0.0.0.0"'` does not work — it expands to a bare `0.0.0.0`
and fails to compile. Use `BVIEW_BIND_HOST` instead.

**Bind address and advertised address are distinct.** `0.0.0.0` means "every
interface" and is not something a client can connect to, so it is never
printed: the URL falls back to `localhost`. For real cross-machine access set
`BVIEW_WS_TEMPLATE` to the address clients should actually use, for example
behind a proxy that terminates TLS:

```shell
export BVIEW_WS_TEMPLATE='wss://example.internal:{port}'
```

`{port}` expands to the port the bview server actually bound, so this form is
only correct when the proxy exposes that same port externally — as a
port-preserving TLS terminator does. Where the external port differs, write it
literally instead:

```shell
export BVIEW_WS_TEMPLATE='wss://example.internal:8443'
```

**wsServer compatibility:** `ws_socket_open()` keeps its signature and its
all-interfaces behaviour. The patch adds `ws_socket_open_on(bindaddr, port)`
alongside it, so nothing else linking against wsServer is affected.

**Rebuild note:** the patch modifies `src/wsServer/src/ws.c`, so `libws.a` must
be rebuilt. A full `make` handles this; patching a tree with a prebuilt
`libws.a` and rebuilding only the bview targets produces an
`undefined reference to ws_socket_open_on` link error.

**Upstream change (refreshed 2026-11-30):** the stock binaries follow upstream's
gview client and URL format (see local-bview above). `bview-comphy2D` and
`bview-comphy3D` keep the contract described here: they bind loopback, take
`BVIEW_*` overrides and print `?ws://` URLs. With a single-port
`DISPLAY_RANGE`, the patched tree now records the bound port. The printed URL
and `{port}` therefore show the real port instead of 0. In a patched tree this
also applies to the stock binaries, but only in that non-default configuration. The patch has not been tested
against a browser client running the new protocol.

**Packaging note:** Our GitHub Release tarballs intentionally exclude this patch. To enable it during installation, pass `--comphy-bview` to the installer. It cannot be combined with `--local-bview`; the installer refuses both, since the two patches rewrite the same regions of `src/display.h`.

---

### 2026-11-23-restore-field-name-bounds.patch

**Platform:** All
**Files modified:** `src/output.h`
**Applied by default:** yes, and included in release tarballs

Bounds the field-name length that `restore()` reads from a dump file.

Upstream sizes a stack array from that length (`char name[len + 1]`). A dump
is external data, so a corrupt or crafted file can request up to 4 GiB of
stack and crash the solver before any check runs. The read was also checked
only for "at least one item", so a truncated name was accepted.

**What it changes:**
- Reads names into a fixed 4097-byte buffer
- Rejects a zero or oversized length with `restore(): error: invalid field-name length`
- Requires the whole name to be read, otherwise `restore(): error: expecting s.name`

**Limitation:** a field name of 4097 bytes or more can be dumped but no
longer restored. Basilisk does not generate names of that size.

---

## Applying Patches Manually

To apply a patch to an existing Basilisk installation:

```shell
cd /path/to/basilisk
curl -O https://raw.githubusercontent.com/comphy-lab/basilisk-C/main/patches/PATCH_NAME.patch
patch -p1 < PATCH_NAME.patch

# Rebuild
cd src
make clean
make
```

To reverse a patch:
```shell
patch -R -p1 < PATCH_NAME.patch
```

## Creating New Patches

When creating a new patch for this repository:

1. Set up temporary directories:
   ```shell
   PATCH_WORK=$(mktemp -d)
   mkdir -p "$PATCH_WORK/old-basilisk/src" "$PATCH_WORK/new-basilisk/src"
   ```

2. Copy source files to both directories:
   ```shell
   cp /path/to/basilisk/src/file.c "$PATCH_WORK/old-basilisk/src/"
   cp /path/to/basilisk/src/file.c "$PATCH_WORK/new-basilisk/src/"
   ```

3. Make changes only to files in `new-basilisk/`

4. Create metadata header and generate patch:
   ```shell
   cat > "$PATCH_WORK/header.txt" << 'EOF'
   # Patch: your-patch-name
   # Author: Your Name <your@email.com>
   # Date: YYYY-MM-DD
   # Description: Brief description
   #
   # Platform: All
   # Files: src/file.c
   #
   EOF

   cd "$PATCH_WORK"
   cat header.txt > patch.diff
   diff -rN -u old-basilisk new-basilisk >> patch.diff
   ```

5. Test the patch applies cleanly:
   ```shell
   patch --dry-run -p1 -d /path/to/basilisk < patch.diff
   ```

6. Save to patches directory and update this README:
   ```shell
   cp patch.diff /path/to/patches/YYYY-MM-DD-description.patch
   ```

## Upstream Status

| Patch | Submitted Upstream | Status |
|-------|-------------------|--------|
| macos-mman-compatibility | No | comphy-lab maintained |
| local-bview | No | comphy-lab maintained |
| comphy-bview | No | comphy-lab maintained |
| restore-field-name-bounds | No | comphy-lab maintained; worth sending upstream |

Patches marked as "comphy-lab maintained" are specific to our workflow or haven't been submitted upstream yet. If you believe a patch should be submitted to the main Basilisk project, please open an issue.

## Deprecated Patches

### 2026-01-13-mpi-tree-dump-header-fix.patch_deprecated

**Status:** Deprecated as of 2026-01-27
**Reason:** Fix incorporated upstream in a more comprehensive form

The upstream Darcs patch (committed 2026-01-24) not only fixed the uninitialized `header.n` values in `output.h` but also added safety guards in `foreach_cell.h` to prevent similar issues. The upstream implementation is more thorough and addresses the root cause.

**Original issue:** MPI dumps left `header.n` uninitialized, causing failures when restoring MPI-generated dumps in serial mode.

**Upstream fix:** The fix moves `header.n` initialization outside the `#if MULTIGRID_MPI` block and adds additional safety checks in the foreach cell macros.
