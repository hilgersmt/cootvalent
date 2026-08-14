#!/usr/bin/env bash
# Install the Cootvalent extension suite into ~/.coot-preferences/
# (Coot autoloads every *.py there at startup.) Additive + reversible.
set -e
SRC="$(cd "$(dirname "$0")" && pwd)"
DEST="$HOME/.coot-preferences"
mkdir -p "$DEST"
for f in cvpaths.py cootvalent-help.py ligand-from-smiles.py covalent-link.py covalent-detect.py cootvalent-keys.py cootvalent-mcp-bridge.py; do
  cp "$SRC/$f" "$DEST/$f" && echo "installed  $f  ->  $DEST/"
done
# Shared covalent-chemistry registry (single source of truth for the extensions
# above; they load it and fall back to their own literals if it is absent).
mkdir -p "$DEST/cov-links"
for f in families.json covlinks_loader.py README.md; do
  cp "$SRC/cov-links/$f" "$DEST/cov-links/$f" && echo "installed  cov-links/$f  ->  $DEST/cov-links/"
done
# bcoot-console: iTerm2 launcher (bcoot + a live MCP transcript pane; optional
# --with-claude cockpit). macOS/iTerm2-only convenience; installed to ~/bin if present.
if [ -d "$HOME/bin" ] && [ -f "$SRC/bcoot-console" ]; then
  cp "$SRC/bcoot-console" "$HOME/bin/bcoot-console" && chmod 755 "$HOME/bin/bcoot-console" \
    && echo "installed  bcoot-console  ->  $HOME/bin/  (iTerm2 launcher; run: bcoot-console [--with-claude] DIR files...)"
fi
echo
echo "Optional: ./install-bcoot-cli.sh  -- make bcoot load .mtz/.cif/.map named on"
echo "          the command line (coords + 2Fo-Fc/Fo-Fc maps + ligand dict in one go)."
echo
echo "Done. Restart bcoot (or coot)."
echo "  - Classic Coot (with coot_python): a 'Cootvalent' menu appears."
echo "  - bandicoot (no coot_python): use the console functions"
echo "      cv_declare()  cv_propagate()  cv_full()"
echo "    (keys are OFF by default -- native accelerators can shadow/destroy;"
echo "     opt in with cootvalent_bind_keys(...) once you confirm a free key)."
echo "(bandicoot_backend.py is a separate EXTERNAL MCP driver, not a Coot extension -- not installed here.)"
echo "Uninstall:  rm $DEST/{cvpaths,ligand-from-smiles,covalent-link,covalent-detect,cootvalent-keys}.py"
echo "            rm -r $DEST/cov-links"
