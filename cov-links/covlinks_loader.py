"""cov-links loader (cootvalent side).

Turns the stack-neutral ``families.json`` registry into the in-memory structures
cootvalent otherwise hardcodes, so the covalent chemistry lives in exactly one
place and stops drifting from PyKeko's copy.

Pure data, stdlib json only -- importable from Coot's Python or ccp4-python alike.
Named ``covlinks_loader`` (not ``loader``) to avoid clobbering a stray ``loader``
module in Coot's shared namespace.

Consumers (covalent-link.py, cootvalent-keys.py) resolve the cov-links dir via
$COOTVALENT_COVLINKS, then ~/.coot-preferences/cov-links, then a dir beside the
script, and fall back to their own hardcoded literals if none is found.
"""

import json
import os

_REGISTRY = os.path.join(os.path.dirname(os.path.abspath(__file__)), "families.json")


def load(path=None):
    """Return the raw parsed registry dict."""
    with open(path or _REGISTRY) as fh:
        return json.load(fh)


def _by_family(reg=None):
    reg = reg or load()
    return {f["family"]: f for f in reg["families"]}


# --- replacements for the hardcoded literals -------------------------------

def families(reg=None):
    """Replacement for covalent-link.py FAMILIES (keyed F1..F6)."""
    return _by_family(reg)


def reaction_smarts(reg=None):
    """Replacement for cootvalent-keys.py _REACT_RXN.

    Returns {family_id: smarts} plus the "CAA" alias for F3 the code expects.
    """
    fam = _by_family(reg)
    rxn = {fid: f["reaction_smarts"] for fid, f in fam.items() if f.get("reaction_smarts")}
    if "F3" in rxn:
        rxn["CAA"] = rxn["F3"]
    return rxn


def family_geometry(family_id, reg=None):
    """S-Cb bond + angle targets for _build_link_cif."""
    return _by_family(reg)[family_id]["geometry"]


def link_angles(family_id, reg=None):
    """Normalized angle triple for the link-CIF builder:

        {"cb_sg_cb": (val, esd),
         "sg_cb_ca": (val, esd) | None,
         "sg_cb_cg": (val, esd) | None}

    ``sg_cb_ca`` is the carbonyl/first-neighbour angle regardless of its registry
    key name (SG_Cb_Ca / SG_Cb_CO / SG_Cb_O), so the builder stays family-agnostic.
    """
    ang = _by_family(reg)[family_id]["geometry"].get("angles", {})

    def pair(d):
        return (d["value"], d["esd"]) if d else None

    ca = ang.get("SG_Cb_Ca") or ang.get("SG_Cb_CO") or ang.get("SG_Cb_O")
    return {
        "cb_sg_cb": pair(ang.get("CB_SG_Cb")),
        "sg_cb_ca": pair(ca),
        "sg_cb_cg": pair(ang.get("SG_Cb_Cg")),
    }


def link_id(family_id, reg=None):
    """Canonical link-dict id (reconciled: F4=CYS-EPX, F6=CYS-RVC)."""
    return _by_family(reg)[family_id]["link_id"]


def declarable(reg=None, require_validated=False):
    """Replacement for cootvalent-keys.py DECLARABLE.

    Default returns ALL families with a link_id + geometry (un-gates F4/F5/F6,
    whose CIFs already exist). require_validated=True keeps only validated
    families -- which reproduces the historical ("F1","F2","F3","CAA") gate.
    """
    fam = _by_family(reg)
    out = []
    for fid, f in fam.items():
        if not (f.get("link_id") and f.get("geometry")):
            continue
        if require_validated and f.get("validation", {}).get("status") != "validated":
            continue
        out.append(fid)
    if "F3" in out:
        out.append("CAA")
    return tuple(out)


if __name__ == "__main__":  # quick self-check
    reg = load()
    print("families:", [f["family"] for f in reg["families"]])
    print("reaction_smarts keys:", sorted(reaction_smarts(reg).keys()))
    print("declarable (all):", declarable(reg))
    print("declarable (validated only):", declarable(reg, require_validated=True))
    for fid in ("F1", "F2", "F3", "F4", "F5", "F6"):
        print(fid, link_id(fid, reg), "S-Cb", family_geometry(fid, reg)["S_Cb"]["dist"],
              "angles", link_angles(fid, reg))
