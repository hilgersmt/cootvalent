"""cvpaths -- machine-portable path resolution for the cootvalent extensions.

Every external path (CCP4 setup script, ccp4-python, monomer-library roots)
resolves via an ENV OVERRIDE first, then AUTO-DETECTION (newest
``/Applications/ccp4-*`` and ``/Applications/bandicoot-*`` dirs, plus
``$CCP4`` / ``$CLIBD_MON`` / ``$COOT_PREFIX``) -- so moving to a new machine
needs no source edits. Getters return ``None`` when nothing plausible is found;
callers keep a hardcoded default as the last resort.

Env overrides (highest priority):
  COOTVALENT_CCP4_SETUP   full path to ccp4.setup-sh
  COOTVALENT_CCP4_PYTHON  full path to ccp4-python
  COOTVALENT_MON_ROOT     a monomer-library root dir (prepended to the search)
  CCP4, CLIBD_MON, COOT_PREFIX are also honoured (standard CCP4/Coot vars).
"""

import os
import glob


def _newest(pattern):
    """Newest match for a glob with a version in the dir name (reverse sort)."""
    hits = sorted(glob.glob(pattern), reverse=True)
    return hits[0] if hits else None


def _ccp4_bin():
    return os.path.join(os.environ["CCP4"], "bin") if os.environ.get("CCP4") else None


def ccp4_setup():
    """Path to ccp4.setup-sh, or None."""
    ccp4b = _ccp4_bin()
    for c in (os.environ.get("COOTVALENT_CCP4_SETUP"),
              os.environ.get("CCP4_SETUP"),
              os.path.join(ccp4b, "ccp4.setup-sh") if ccp4b else None,
              _newest("/Applications/ccp4-*/bin/ccp4.setup-sh")):
        if c and os.path.exists(c):
            return c
    return None


def ccp4_python():
    """Path to ccp4-python (has RDKit + gemmi), or None."""
    ccp4b = _ccp4_bin()
    for c in (os.environ.get("COOTVALENT_CCP4_PYTHON"),
              os.environ.get("CCP4_PYTHON"),
              os.path.join(ccp4b, "ccp4-python") if ccp4b else None,
              _newest("/Applications/ccp4-*/bin/ccp4-python")):
        if c and os.path.exists(c):
            return c
    return None


def monomer_roots():
    """Ordered, de-duplicated list of monomer-library roots to search."""
    coot_prefix = os.environ.get("COOT_PREFIX")
    cands = [
        os.environ.get("COOTVALENT_MON_ROOT"),
        os.environ.get("CLIBD_MON"),
        _newest("/Applications/ccp4-*/lib/data/monomers"),
        os.path.join(coot_prefix, "share/coot/lib/data/monomers") if coot_prefix else None,
        _newest("/Applications/bandicoot-*/share/coot/lib/data/monomers"),
    ]
    seen, out = set(), []
    for c in cands:
        if c and c not in seen:
            seen.add(c)
            out.append(c)
    return out


if __name__ == "__main__":
    print("ccp4_setup   :", ccp4_setup())
    print("ccp4_python  :", ccp4_python())
    print("monomer_roots:", monomer_roots())
