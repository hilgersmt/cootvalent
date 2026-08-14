#!/usr/bin/env bash
# Install the bcoot CLI file-type wrapper into the Bandicoot bin directory.
#
# Turns `bcoot` (normally just a symlink to `coot`) into a launcher that also
# loads .mtz (auto 2Fo-Fc + Fo-Fc), .cif (ligand dictionary), and
# .map/.mrc/.ccp4 named on the command line -- so one invocation loads coords +
# maps + dicts together (see the header of ./bcoot for the full routing table).
#
# Additive + reversible: the original `bcoot` is preserved (a symlink is
# recreated on revert; a real file is backed up to bcoot.pre-cootvalent).
# This is OPT-IN and separate from install.sh because it writes into the
# Bandicoot app bundle, not ~/.coot-preferences/.
set -e
SRC="$(cd "$(dirname "$0")" && pwd)"

if [ ! -f "$SRC/bcoot" ]; then
  echo "install-bcoot-cli: $SRC/bcoot not found" >&2; exit 1
fi

# Locate the bandicoot bin dir (where the real `coot` wrapper lives).
BIN=""
if command -v coot >/dev/null 2>&1; then
  BIN="$(cd "$(dirname "$(command -v coot)")" 2>/dev/null && pwd)"
fi
if [ -z "$BIN" ] || [ ! -x "$BIN/coot" ]; then
  for d in $(ls -d /Applications/bandicoot-*/bin 2>/dev/null | sort -V -r); do
    [ -x "$d/coot" ] && BIN="$d" && break
  done
fi
if [ -z "$BIN" ] || [ ! -x "$BIN/coot" ]; then
  echo "install-bcoot-cli: could not locate the bandicoot 'coot' wrapper." >&2
  echo "  Install manually: cp '$SRC/bcoot' <bandicoot>/bin/bcoot && chmod 755 <bandicoot>/bin/bcoot" >&2
  exit 1
fi

TARGET="$BIN/bcoot"
REVERT=""
if [ -L "$TARGET" ]; then
  # stock layout: bcoot -> coot. Recreate the symlink to revert.
  REVERT="ln -sf coot '$TARGET'"
elif [ -e "$TARGET" ]; then
  # a real file already there (e.g. a prior install): back it up.
  cp -p "$TARGET" "$TARGET.pre-cootvalent"
  echo "backed up existing bcoot -> $TARGET.pre-cootvalent"
  REVERT="mv '$TARGET.pre-cootvalent' '$TARGET'"
fi

rm -f "$TARGET"
cp "$SRC/bcoot" "$TARGET"
chmod 755 "$TARGET"
echo "installed  bcoot CLI wrapper  ->  $TARGET"
echo
echo "Try:     bcoot model.pdb data.mtz ligand.cif      # coords + maps + dict in one command"
echo "Inspect: BCOOT_CLI_DEBUG=1 bcoot ...              # prints rewritten argv, does not launch"
echo "Revert:  ${REVERT:-ln -sf coot '$TARGET'}"
