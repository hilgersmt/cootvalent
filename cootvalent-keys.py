# cootvalent-keys.py  --  bandicoot / Coot key bindings for the covalent workflow
#
# Bandicoot has no coot_python, a stubbed coot_toolbar_button, and invisible-stub
# GTK dialogs -- so a menu/toolbar/input-dialog cannot be added from Python here.
# Key bindings DO work (C-level dispatch, no coot_python needed), so this file
# wires the zero-input covalent actions to Ctrl+<letter>:
#
#   Ctrl+L  declare covalent link (auto-detect the placed warhead + declare)
#   Ctrl+P  propagate covalent ligand to every NCS copy of the Cys
#   Ctrl+U  full: propagate + refine via refmac.sh (-W waters)
# (Ctrl+R is deliberately avoided -- Coot's native rock-view owns it; the other
#  native Ctrl combos are W/F/B/C/M.)
#
# All three are INPUT-FREE: they auto-detect the ligand heavy atom sitting
# 1.2-2.6 A from a CYS SG, so the ligand must already be built/placed near the
# Cys (see "Ligand from SMILES" / ligand_from_smiles() in the console for that).
#
# Ctrl+U needs an MTZ + ligand dictionary. It guesses them from the model's
# directory (<LIGCODE>.cif or LIG.cif; the sole/newest *.mtz). Override once
# from the console if the guess is wrong:
#     cootvalent_set_refine(mtz="/path/data.mtz", lig_dict="/path/LIG.cif")
#
# Load order does not matter: the callbacks resolve declare/propagate/detect at
# key-press time, not at import.  ASCII-only.

import os, re, glob, subprocess, coot

# External tool paths resolve via cvpaths (env override -> auto-detect newest
# /Applications/ccp4-* -> default), so a new machine needs no source edits.
def _import_cvpaths():
    import sys
    cands = [os.environ.get("COOTVALENT_DIR"), os.path.expanduser("~/.coot-preferences")]
    try:
        cands.append(os.path.dirname(os.path.abspath(__file__)))
    except NameError:
        pass
    for _d in cands:
        if _d and os.path.isfile(os.path.join(_d, "cvpaths.py")):
            if _d not in sys.path:
                sys.path.insert(0, _d)
            try:
                import cvpaths as _p
                return _p
            except Exception:
                return None
    return None


_paths = _import_cvpaths()
CCP4_SETUP = (_paths.ccp4_setup() if _paths else None) or "/Applications/ccp4-9/bin/ccp4.setup-sh"
CCP4_PYTHON = (_paths.ccp4_python() if _paths else None) or "/Applications/ccp4-9/bin/ccp4-python"


def _load_covlinks():
    """Locate + import the shared cov-links registry loader, or return None."""
    import sys
    cands = [os.environ.get("COOTVALENT_COVLINKS"),
             os.path.expanduser("~/.coot-preferences/cov-links")]
    try:
        cands.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cov-links"))
    except NameError:
        pass
    for d in cands:
        if d and os.path.isfile(os.path.join(d, "families.json")):
            if d not in sys.path:
                sys.path.insert(0, d)
            try:
                import covlinks_loader as _l
                return _l
            except Exception:
                return None
    return None


_covlinks = _load_covlinks()

# Per-family warhead reduction: transform the UNREACTED SMILES to the covalent
# PRODUCT form (minus the S, which the link adds), so the built ligand has the
# correct reacted geometry (sp2/sp3) and bond order for fitting -- rather than
# the linear alkyne/planar alkene you'd otherwise place and then have to bend.
_REACT_RXN = {
    # F2 butynamide / ynamide: warhead C#C conjugated to amide -> vinyl C=C
    "F2": "[C:1]#[C:2][C:3](=[O:4])[N:5]>>[C:1]=[C:2][C:3](=[O:4])[N:5]",
    # F1 acrylamide: warhead C=C conjugated to amide -> saturated C-C
    "F1": "[C:1]=[C:2][C:3](=[O:4])[N:5]>>[C:1][C:2][C:3](=[O:4])[N:5]",
    # F3 alpha-halo-acetamide SN2 (incl. alpha-chlorofluoroacetamide, CFA): the
    # halide leaves, the alpha carbon keeps its other substituents (e.g. F) and
    # gains an H (the placeholder the link deletes to bond S). No order change.
    "F3": "[Cl,Br,I][C:1][C:3](=[O:4])[N:5]>>[C:1][C:3](=[O:4])[N:5]",
    "CAA": "[Cl,Br,I][C:1][C:3](=[O:4])[N:5]>>[C:1][C:3](=[O:4])[N:5]",
    # F4 epoxide -> beta-hydroxy thioether: the ring opens, one carbon keeps the
    # O as a hydroxyl, the S-carbon gains an H placeholder.
    "F4": "[C:1]1[O:2][C:3]1>>[C:1]([O:2])[C:3]",
    # F5 maleimide -> 3-thiosuccinimide: the ring C=C saturates (both ring
    # carbons gain H; the S-carbon's is the placeholder).
    "F5": "[C:1](=[O:6])[C:2]=[C:3][C:4](=[O:7])>>[C:1](=[O:6])[C:2][C:3][C:4](=[O:7])",
    # F6 reversible ketone/aldehyde -> hemithioketal: C=O becomes an sp3 C-OH
    # (S adds to the carbonyl C). Only a true ketone/aldehyde (C=O flanked by
    # C/H, NOT an amide/acid) matches. NOTE: reversible + can match the wrong
    # carbonyl in a poly-ketone; check the built ligand before trusting it.
    "F6": "[#6:9][C:1](=[O:2])[#6,#1:8]>>[#6:9][C:1]([O:2])[#6,#1:8]",
}

# The shared cov-links registry is the single source of truth for the reactions
# when installed; the literal above is the fallback.
if _covlinks:
    try:
        _REACT_RXN = dict(_covlinks.reaction_smarts())
    except Exception:
        pass

_REACT_WORKER = r'''
import sys, json
from rdkit import Chem
from rdkit.Chem import AllChem
job = json.load(sys.stdin)
m = Chem.MolFromSmiles(job["smiles"])
if m is None:
    print(json.dumps({"error": "unparseable SMILES"})); sys.exit(0)
r = AllChem.ReactionFromSmarts(job["rxn"])
prods = r.RunReactants((m,))
if not prods:
    print(json.dumps({"error": "warhead pattern not matched"})); sys.exit(0)
p = prods[0][0]
try:
    Chem.SanitizeMol(p)
except Exception as e:
    print(json.dumps({"error": "sanitize: %s" % e})); sys.exit(0)
print(json.dumps({"smiles": Chem.MolToSmiles(p)}))
'''


def _reacted_smiles(smiles, family):
    """Return the covalent-product SMILES for a warhead family, or (None, reason).
    Runs RDKit under ccp4-python (Coot's own Python lacks RDKit)."""
    rxn = _REACT_RXN.get(family)
    if rxn is None:
        return None, "no reaction defined for family %s" % family
    import json as _json, tempfile
    src = os.path.join(tempfile.gettempdir(), "cv_react_worker.py")
    open(src, "w").write(_REACT_WORKER)
    cmd = '. "%s" >/dev/null 2>&1; exec "%s" "%s"' % (CCP4_SETUP, CCP4_PYTHON, src)
    try:
        p = subprocess.Popen(["bash", "-c", cmd], stdin=subprocess.PIPE,
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out, err = p.communicate(_json.dumps({"smiles": smiles, "rxn": rxn}).encode(),
                                 timeout=120)
        res = _json.loads(out.decode("utf-8", "ignore").strip().splitlines()[-1])
    except Exception as e:
        return None, "reaction subprocess failed: %s" % e
    if res.get("error"):
        return None, res["error"]
    return res.get("smiles"), None

DECLARABLE = ("F1", "F2", "F3", "CAA")   # classes the declare side can build
# The cov-links registry un-gates F4/F5/F6 (their link CIFs/geometry exist);
# pass require_validated=True to it to keep only the historical validated set.
if _covlinks:
    try:
        DECLARABLE = _covlinks.declarable()
    except Exception:
        pass
KEY_REFINE_MTZ = None                    # Ctrl+U overrides (None => auto-guess)
KEY_REFINE_DICT = None
KEY_REFINE_REF_FIRST = True              # default: refine reference copy before propagating
KEY_REFINE_NCYC = 6                      # targeted covalent refine: quick fit, few cycles
KEY_REFINE_WATERS = False                # targeted covalent refine: no water picking


def cootvalent_set_refine(mtz=None, lig_dict=None, refine_ref_first=None,
                          ncyc=None, add_waters=None):
    """Set the MTZ / ligand-dict / refine strategy that Ctrl+U / cv_full use
    (persists for the session). refine_ref_first=True refines the reference copy
    alone before propagating its pose to the other NCS chains (one extra refmac
    pass; cleaner NCS templates). cv_full is a *targeted ligand refine*, so it
    defaults to a quick pass -- ncyc=6, add_waters=False (no water picking); bump
    ncyc or enable add_waters=True for a fuller refinement."""
    global KEY_REFINE_MTZ, KEY_REFINE_DICT, KEY_REFINE_REF_FIRST
    global KEY_REFINE_NCYC, KEY_REFINE_WATERS
    if mtz is not None:
        KEY_REFINE_MTZ = mtz
    if lig_dict is not None:
        KEY_REFINE_DICT = lig_dict
    if refine_ref_first is not None:
        KEY_REFINE_REF_FIRST = bool(refine_ref_first)
    if ncyc is not None:
        KEY_REFINE_NCYC = int(ncyc)
    if add_waters is not None:
        KEY_REFINE_WATERS = bool(add_waters)
    print("[cootvalent] Ctrl+U will use  mtz=%s  dict=%s  refine_ref_first=%s  "
          "ncyc=%d  waters=%s"
          % (KEY_REFINE_MTZ, KEY_REFINE_DICT, KEY_REFINE_REF_FIRST,
             KEY_REFINE_NCYC, KEY_REFINE_WATERS))


def _resolve(name):
    """Find a Coot/plugin function by name across every namespace it might live
    in: this module, __main__, builtins, and the already-loaded coot modules
    (coot_utils holds bare helpers like merge_molecules; use sys.modules so we
    never re-import/re-exec them)."""
    import sys
    g = globals()
    if name in g and g[name] is not None:
        return g[name]
    srcs = []
    try:
        import __main__
        srcs.append(vars(__main__))
    except Exception:
        pass
    import builtins
    srcs.append(vars(builtins))
    for modname in ("coot_utils", "coot_load_modules", "coot_gui", "coot"):
        mod = sys.modules.get(modname)
        if mod is not None:
            srcs.append(vars(mod))
    for s in srcs:
        f = s.get(name)
        if f is not None:
            return f
    return None


def _cf(name):
    """Resolve a Coot API function whether it's a coot.<name> attribute or a
    bare-only name. bandicoot exposes some fns (map_sigma, molecule_centre,
    rotation_centre, ...) only as bare names, so coot.<name> AttributeErrors."""
    return getattr(coot, name, None) or _resolve(name)


def _imol():
    try:
        return coot.first_coords_imol()
    except Exception:
        return 0


def _status(msg):
    print("[cootvalent] " + msg)
    try:
        coot.add_status_bar_text("[cootvalent] " + msg)
    except Exception:
        pass


def _norm_family(f):
    return "CAA" if f == "F3" else f


def _model_molecules():
    """All valid coordinate molecules, lowest first (falls back to first_coords)."""
    n = getattr(coot, "graphics_n_molecules", None)
    ok = getattr(coot, "is_valid_model_molecule", None)
    if n is None or ok is None:
        return [_imol()]
    try:
        return [i for i in range(n()) if ok(i)]
    except Exception:
        return [_imol()]


def _first_map():
    """Return a valid map molecule number, or -1."""
    n = getattr(coot, "graphics_n_molecules", None)
    ok = getattr(coot, "is_valid_map_molecule", None)
    if n and ok:
        try:
            maps = [i for i in range(n()) if ok(i)]
            if maps:
                return maps[-1]   # most recently made
        except Exception:
            pass
    return -1


# ---------------------------------------------------------------------------
# Ligand-input resolution: a SMILES string, a .smi file, a .cif dictionary, or
# auto-detect a .smi/.cif in the working directory.
# ---------------------------------------------------------------------------
def _read_smi(path):
    """First SMILES token from a .smi file (ignores blank/# lines; name may follow)."""
    try:
        for line in open(path):
            line = line.strip()
            if line and not line.startswith("#"):
                return line.split()[0]
    except Exception:
        pass
    return None


def _cif_comp_id(path):
    """The monomer comp id from a restraint CIF (its data_comp_<ID> block)."""
    try:
        for line in open(path):
            s = line.strip()
            if s.startswith("data_comp_") and s != "data_comp_list":
                return s[len("data_comp_"):]
    except Exception:
        pass
    return None


_CIF2SMI_WORKER = r'''
import sys, gemmi
from rdkit import Chem, Geometry
doc = gemmi.cif.read(sys.argv[1])
block = next((b for b in doc if b.name.startswith("comp_") and b.name != "comp_list"), None)
if block is None:
    print(""); sys.exit(0)
ids = list(block.find_loop("_chem_comp_atom.atom_id"))
els = list(block.find_loop("_chem_comp_atom.type_symbol"))
def col(*names):
    for n in names:
        v = list(block.find_loop(n))
        if v: return v
    return []
xs = col("_chem_comp_atom.x", "_chem_comp_atom.pdbx_model_Cartn_x_ideal")
ys = col("_chem_comp_atom.y", "_chem_comp_atom.pdbx_model_Cartn_y_ideal")
zs = col("_chem_comp_atom.z", "_chem_comp_atom.pdbx_model_Cartn_z_ideal")
b1 = list(block.find_loop("_chem_comp_bond.atom_id_1"))
b2 = list(block.find_loop("_chem_comp_bond.atom_id_2"))
bt = list(block.find_loop("_chem_comp_bond.type")) or list(block.find_loop("_chem_comp_bond.value_order"))
BO = {"SINGLE": Chem.BondType.SINGLE, "DOUBLE": Chem.BondType.DOUBLE,
      "TRIPLE": Chem.BondType.TRIPLE, "AROMATIC": Chem.BondType.AROMATIC,
      "AROM": Chem.BondType.AROMATIC, "DELOC": Chem.BondType.AROMATIC}
rw = Chem.RWMol(); idx = {}; xyz = {}
for i, (aid, el) in enumerate(zip(ids, els)):
    if el.strip().upper() == "H":
        continue
    idx[aid] = rw.AddAtom(Chem.Atom(el.strip().capitalize()))
    try:
        xyz[idx[aid]] = (float(xs[i]), float(ys[i]), float(zs[i]))
    except Exception:
        pass
for a1, a2, t in zip(b1, b2, bt):
    if a1 in idx and a2 in idx:
        rw.AddBond(idx[a1], idx[a2], BO.get(t.strip().upper(), Chem.BondType.SINGLE))
m = rw.GetMol()
try:
    Chem.SanitizeMol(m)
    if len(xyz) == m.GetNumAtoms():
        conf = Chem.Conformer(m.GetNumAtoms())
        for i, p in xyz.items():
            conf.SetAtomPosition(i, Geometry.Point3D(*p))
        m.AddConformer(conf, assignId=True)
        Chem.AssignStereochemistryFrom3D(m)
    print(Chem.MolToSmiles(m))
except Exception:
    print("")
'''


def _smiles_from_cif(cif):
    """Derive a canonical SMILES (stereo from the dict's 3D ideal coords) from a
    monomer CIF's atom/bond graph, so a .cif ligand goes through the same
    react->build path as SMILES. Runs gemmi+RDKit under ccp4-python. Or None."""
    import tempfile
    src = os.path.join(tempfile.gettempdir(), "cv_cif2smi.py")
    try:
        open(src, "w").write(_CIF2SMI_WORKER)
        cmd = '. "%s" >/dev/null 2>&1; exec "%s" "%s" "%s"' % (CCP4_SETUP, CCP4_PYTHON, src, cif)
        p = subprocess.Popen(["bash", "-c", cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out, _err = p.communicate(timeout=120)
        lines = [l for l in out.decode("utf-8", "ignore").splitlines() if l.strip()]
        return (lines[-1].strip() or None) if lines else None
    except Exception as e:
        _status("cif->SMILES failed for %s: %s" % (cif, e)); return None


def _cif_source(path):
    """A .cif ligand source: derive a SMILES so it gets reacted like the other
    inputs; fall back to using the dictionary verbatim (unreacted) if that fails."""
    smi = _smiles_from_cif(path)
    if smi:
        return {"kind": "smiles", "smiles": smi, "src": "%s (SMILES from dict)" % path}
    _status("could not derive a SMILES from %s; using the dictionary verbatim -- the "
            "warhead will NOT be reacted. Supply a reacted .cif, or a SMILES/.smi "
            "source (which auto-react)." % path)
    return {"kind": "cif", "path": path, "src": path}


def _resolve_ligand_input(spec=None, wd=None):
    """Return {'kind':'smiles'|'cif', ...} for a ligand source, or None.

    spec: a SMILES string, a .smi/.cif path, or None to auto-detect a .smi
    (then .cif) in the working directory."""
    wd = wd or os.getcwd()
    if spec:
        s = spec.strip()
        if os.path.isfile(s):
            if s.lower().endswith(".smi"):
                smi = _read_smi(s)
                return {"kind": "smiles", "smiles": smi, "src": s} if smi else None
            if s.lower().endswith((".cif", ".mmcif")):
                return _cif_source(s)
        # otherwise treat it as a SMILES string
        return {"kind": "smiles", "smiles": s, "src": "console SMILES"}
    # auto-detect in the WD: .smi first, then a plain .cif (skip link/mod dicts)
    smis = sorted(glob.glob(os.path.join(wd, "*.smi")))
    if smis:
        smi = _read_smi(smis[0])
        if smi:
            return {"kind": "smiles", "smiles": smi, "src": smis[0]}
    cifs = [c for c in sorted(glob.glob(os.path.join(wd, "*.cif")))
            if not re.search(r"(link|mod2|-mod|_link)", os.path.basename(c), re.I)]
    if cifs:
        return _cif_source(cifs[0])
    return None


def _build_from_cif(cif, chain, resno, name="LIG"):
    """Build the ligand directly from a restraint CIF (get_monomer) and move it to
    the Cys SG. No SMILES reaction -- the dictionary is used as-is."""
    comp = _cif_comp_id(cif) or name
    try:
        coot.read_cif_dictionary(cif)
    except Exception as e:
        _status("could not read %s: %s" % (cif, e)); return None
    gm = _resolve("get_monomer") or getattr(coot, "get_monomer", None)
    if gm is None:
        _status("get_monomer unavailable; cannot build from a cif"); return None
    lig = gm(comp)
    if lig is None or lig < 0:
        _status("could not build monomer %s from %s" % (comp, cif)); return None
    try:                                    # move the monomer onto the SG (view centre)
        c = _cf("molecule_centre")(lig)
        rc = _cf("rotation_centre")()
        coot.translate_molecule_by(lig, rc[0] - c[0], rc[1] - c[1], rc[2] - c[2])
    except Exception:
        pass
    _status("built %s (comp %s) from %s as molecule %d near %s/%s (NOT merged). "
            "Fit it, then cv_merge_ligand() and cv_declare()."
            % (name, comp, cif, lig, chain, resno))
    return lig


def cv_build_at_cys(ligand=None, chain=None, resno=None, name="LIG", family="F2"):
    """Build a ligand near a given Cys, as a SEPARATE molecule to fit.

    `ligand` may be:
      - a SMILES string (reacted per `family` before building; the default), or
      - a path to a .smi file (SMILES read from it, then reacted), or
      - a path to a .cif restraint dictionary (a SMILES is derived from the dict
        and reacted like the others; verbatim get_monomer only if that fails), or
      - None -> auto-detect a .smi (then a .cif) in the working directory.

    For SMILES/`.smi` sources it builds the REACTED covalent-product form for the
    warhead family (F2 alkyne->vinyl, F1 acrylamide->saturated, ...) so you fit the
    correct sp2/sp3 geometry; the S is added later by the link. family=None builds
    the SMILES verbatim. A `.cif` is converted to SMILES (stereo from its 3D ideal
    coords) and reacted the same way; if that derivation fails it falls back to
    building the dictionary verbatim (unreacted).

    Deliberately does NOT merge into the protein. Assumes the protein + map are
    loaded; centres on <chain>/<resno> SG. Then in the GUI drag/orient the ligand
    so its warhead sits ~1.8 A from the SG, then cv_merge_ligand() -> cv_declare().
    Returns the ligand molecule number."""
    if chain is None or resno is None:
        _status("need chain and resno, e.g. cv_build_at_cys('lig.smi', 'A', 145)")
        return None
    src = _resolve_ligand_input(ligand)
    if src is None:
        _status("no ligand input found. Give a SMILES or a .smi/.cif path, or "
                "put a .smi/.cif in the working directory.")
        return None
    prot = _imol()
    # make sure a refinement map is set (so the build can jiggle-fit)
    sirm = getattr(coot, "set_imol_refinement_map", None)
    irm = getattr(coot, "imol_refinement_map", None)
    if sirm:
        cur = irm() if irm else -1
        if cur is None or cur < 0:
            m = _first_map()
            if m >= 0:
                sirm(m)
    # centre on the target Cys SG (starting location for the build)
    try:
        coot.set_go_to_atom_molecule(prot)
        coot.set_go_to_atom_chain_residue_atom_name(chain, int(resno), " SG ")
    except Exception as e:
        _status("could not centre on %s/%s SG: %s" % (chain, resno, e))
    if src["kind"] == "cif":
        _status("ligand from %s (dictionary used directly; no SMILES reaction)" % src["src"])
        return _build_from_cif(src["path"], chain, resno, name)
    # SMILES path (console / .smi)
    smiles = src["smiles"]
    _status("ligand from %s: %s" % (src["src"], smiles))
    if family:
        rsmi, err = _reacted_smiles(smiles, family)
        if rsmi is None:
            _status("could not build reacted form (%s); building the SMILES as "
                    "given. Reason: %s" % (family, err))
        else:
            _status("reacted %s warhead: %s" % (family, rsmi))
            smiles = rsmi
    build = _resolve("ligand_from_smiles")
    if build is None:
        _status("ligand-from-smiles.py not loaded"); return None
    lig = build(smiles, name)
    if lig is None or lig < 0:
        _status("ligand build failed"); return None
    _status("built %s as molecule %d near %s/%s (NOT merged). Drag/orient it in "
            "the density so the warhead is ~1.8 A from the SG, then "
            "cv_merge_ligand() and cv_declare()." % (name, lig, chain, resno))
    return lig


def cv_clear_ligands(comp="LIG"):
    """Remove ALL copies of a ligand comp id: delete matching residues from
    protein molecules and close any lone ligand-only molecules. Use to reset
    after piled-up/overlapping build attempts, then rebuild cleanly."""
    import tempfile, os as _os
    delres = _resolve("delete_residue")
    closem = _resolve("close_molecule")
    n_del = 0
    n_closed = 0
    for imol in list(_model_molecules()):
        pdb = _os.path.join(tempfile.gettempdir(), "cv_clear_%d.pdb" % imol)
        try:
            coot.write_pdb_file(imol, pdb)
        except Exception:
            continue
        has_protein = False
        lig_res = set()
        for line in open(pdb):
            if not line.startswith(("ATOM", "HETATM")):
                continue
            rn = line[17:20].strip(); ch = line[21]
            try:
                rs = int(line[22:26])
            except ValueError:
                continue
            if rn in ("ALA","GLY","SER","CYS","VAL","LEU","ILE","PRO","THR",
                      "MET","PHE","TYR","TRP","ASP","GLU","ASN","GLN","HIS",
                      "LYS","ARG"):
                has_protein = True
            if rn == comp:
                lig_res.add((ch, rs))
        if not lig_res:
            continue
        if has_protein:
            if delres is None:
                _status("delete_residue unavailable; remove %s from mol %d by hand"
                        % (comp, imol)); continue
            for (ch, rs) in sorted(lig_res):
                try:
                    delres(imol, ch, rs, ""); n_del += 1
                except Exception:
                    pass
        else:
            if closem is None:
                _status("close_molecule unavailable; close mol %d by hand" % imol)
                continue
            try:
                closem(imol); n_closed += 1
            except Exception:
                pass
    _status("cleared %s: deleted %d residue(s) from protein(s), closed %d "
            "ligand-only molecule(s)." % (comp, n_del, n_closed))


def cv_merge_ligand(lig_imol=None, protein_imol=None):
    """Merge the built ligand molecule into the protein molecule so cv_declare()/
    cv_propagate() can see them together. With no args, protein = first coords
    molecule and ligand = the newest other model molecule. Call this if a build
    left the ligand as a separate molecule."""
    prot = protein_imol if protein_imol is not None else _imol()
    if lig_imol is None:
        others = [m for m in _model_molecules() if m != prot]
        if not others:
            _status("no separate ligand molecule to merge (only protein loaded)")
            return
        lig_imol = max(others)
    merge = _resolve("merge_molecules")
    if merge is None:
        _status("merge_molecules not found in any namespace; merge by hand: "
                "Edit > Merge Molecules (ligand mol %d into protein mol %d)."
                % (lig_imol, prot))
        return
    try:
        merge([lig_imol], prot)
        _status("merged ligand mol %d into protein mol %d. Now cv_declare()."
                % (lig_imol, prot))
    except Exception as e:
        _status("merge failed: %s" % e)


def cv_warhead_dist(cutoff=6.0):
    """Report the closest ligand-CARBON <-> CYS-SG distances ACROSS all loaded
    molecules (works whether or not the ligand is merged yet), so you can check
    the fit before merging. The nearest carbon is the warhead pick; a real
    S-Cbond is ~1.8 A. Also notes if the winning pair spans two molecules
    (merge with cv_merge_ligand() before cv_declare())."""
    import tempfile, os as _os, math as _math
    _skip = {"HOH", "WAT", "DOD"}
    sgs, cs = [], []   # pooled across every molecule; each tagged with imol
    for imol in _model_molecules():
        pdb = _os.path.join(tempfile.gettempdir(), "cv_probe_%d.pdb" % imol)
        try:
            coot.write_pdb_file(imol, pdb)
        except Exception:
            continue
        for line in open(pdb):
            if not line.startswith(("ATOM", "HETATM")):
                continue
            an = line[12:16].strip(); rn = line[17:20].strip()
            ch = line[21]; el = (line[76:78].strip() or an[:1])
            try:
                rs = int(line[22:26])
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                continue
            if rn == "CYS" and an == "SG":
                sgs.append((imol, ch, rs, xyz))
            elif line.startswith("HETATM") and rn not in _skip and el == "C":
                cs.append((imol, rn, ch, rs, an, xyz))
    if not sgs or not cs:
        _status("need both a Cys SG and a ligand carbon loaded (found %d SG, "
                "%d ligand C)." % (len(sgs), len(cs)))
        return
    pairs = []
    for (limol, rn, lch, lrs, an, lxyz) in cs:
        for (simol, sch, srs, sxyz) in sgs:
            d = _math.sqrt(sum((lxyz[i]-sxyz[i])**2 for i in range(3)))
            if d <= cutoff:
                pairs.append((d, limol, rn, lch, lrs, an, simol, sch, srs))
    pairs.sort()
    if not pairs:
        _status("no ligand carbon within %.1f A of any Cys SG -- move the "
                "ligand closer to the SG, then re-run." % cutoff)
        return
    _status("closest ligand-carbon <-> Cys-SG (nearest = warhead; aim ~1.8 A):")
    for i, (d, limol, rn, lch, lrs, an, simol, sch, srs) in enumerate(pairs[:6]):
        tag = "  <-- WARHEAD" if i == 0 else ""
        span = "" if limol == simol else "  [mols %d/%d]" % (limol, simol)
        print("   %s %s/%d %-4s  <->  CYS %s/%d SG   %.2f A%s%s"
              % (rn, lch, lrs, an, sch, srs, d, tag, span))
    d0, limol0, _, _, _, _, simol0, _, _ = pairs[0]
    if limol0 != simol0:
        _status("warhead pick spans molecules %d (ligand) and %d (protein) -- "
                "run cv_merge_ligand() before cv_declare()." % (limol0, simol0))


def _detect():
    """Scan every loaded model for a covalent ligand; return the detection dict
    (with '_imol' set) for the first model that has one, else None."""
    fn = _resolve("detect_covalent_link")
    if fn is None:
        _status("covalent-detect.py not loaded"); return None
    cands = _model_molecules()
    # try the active molecule first, then the rest
    act = _imol()
    if act in cands:
        cands = [act] + [c for c in cands if c != act]
    for imol in cands:
        try:
            det = fn(imol, None)
        except Exception:
            det = None
        if det and det.get("family"):
            det["_imol"] = imol
            return det
    _status("no covalent warhead found near a CYS SG in any loaded model "
            "(build/place the ligand at the Cys first)")
    return None


def _declarable(det):
    fam = det["family"]
    if fam not in DECLARABLE:
        _status("detected %s (%s) -- not declarable yet; only F1/F2/CAA are built"
                % (fam, det.get("family_name", "")))
        return None
    return _norm_family(fam)


def cv_key_declare():
    det = _detect()
    if det is None:
        return
    imol = det["_imol"]
    fam = _declarable(det)
    if fam is None:
        return
    declare = _resolve("declare_covalent_link")
    if declare is None:
        _status("covalent-link.py not loaded"); return
    try:
        declare(imol, det["sg_cid"], det["warhead_cid"], family=fam, do_refine=False)
        _status("declared %s: %s <-> %s" % (fam, det["sg_cid"], det["warhead_cid"]))
    except Exception as e:
        _status("declare failed: %s" % e)


def _model_dir(imol):
    nm = ""
    try:
        nm = coot.molecule_name(imol)
    except Exception:
        pass
    d = os.path.dirname(nm) if nm else ""
    return d if (d and os.path.isdir(d)) else os.getcwd()


def _cif_data_blocks(path):
    """List the `data_` block head names in a CIF (for link/mod detection)."""
    heads = []
    try:
        with open(path) as fh:
            for ln in fh:
                if ln.startswith("data_"):
                    heads.append(ln.strip().split()[0])
    except Exception:
        pass
    return heads


def _dict_has_cc_triple(path):
    """True if the ligand comp lists any TRIPLE bond -- i.e. an UNREACTED alkyne
    warhead. A reacted covalent product (sp2 vinyl thioether) has none, so a
    TRIPLE means the wrong (pre-reaction) dictionary was picked."""
    try:
        with open(path) as fh:
            for ln in fh:
                p = ln.split()
                if len(p) >= 4 and p[0] not in ("loop_", "data_") \
                   and p[3].upper() == "TRIPLE":
                    return True
    except Exception:
        pass
    return False


def _monomer_only_cif(path):
    """A refinement dict must carry ONLY the monomer -- cootvalent supplies its
    own covalent link. If `path` bundles foreign data_link_/data_mod_ blocks
    (some vendor/AceDRG covalent dicts do), write a monomer-only copy
    (data_comp_list + data_comp_*) to a temp file and return that; refmac aborts
    ("mod ... not found in the list of modifications") when two link systems
    collide. Returns the path unchanged when there is nothing to strip."""
    heads = _cif_data_blocks(path)
    if not any(h.startswith("data_link_") or h.startswith("data_mod_")
               for h in heads):
        return path
    keep, out_lines = False, []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("data_"):
                h = ln.strip().split()[0]
                keep = (h == "data_comp_list" or h.startswith("data_comp_"))
            if keep:
                out_lines.append(ln)
    import tempfile
    out = os.path.join(tempfile.mkdtemp(prefix="cv_mono_"), os.path.basename(path))
    with open(out, "w") as fh:
        fh.writelines(out_lines)
    _status("dict %s bundled a covalent link/mod; using a monomer-only copy for "
            "refinement (cootvalent supplies the link)." % os.path.basename(path))
    return out


def _prep_refine_dict(dic, fam):
    """Validate + sanitise the chosen refinement dict. Rejects an unreacted
    (alkyne) dict when the declared warhead is sp2; strips any bundled link/mod
    so it cannot collide with cootvalent's own link. Returns a usable path or
    None (None -> caller reports 'set the dict explicitly')."""
    if not dic:
        return None
    kind = None
    try:
        kind = FAMILIES.get(fam, {}).get("kind")
    except Exception:
        pass
    if kind == "sp2" and _dict_has_cc_triple(dic):
        _status("refusing dict %s: it has a C#C TRIPLE bond but this warhead is a "
                "reacted sp2 vinyl -- that is an UNREACTED dictionary and would pin "
                "the warhead linear (methyl points into empty density). Supply the "
                "reacted dict: cootvalent_set_refine(lig_dict=...)."
                % os.path.basename(dic))
        return None
    return _monomer_only_cif(dic)


def _guess_refine_inputs(imol, det, fam=None):
    d = _model_dir(imol)
    dic = KEY_REFINE_DICT
    if not dic:
        for cand in (det.get("ligand_comp", "LIG") + ".cif", "LIG.cif"):
            p = os.path.join(d, cand)
            if os.path.exists(p):
                dic = p; break
    dic = _prep_refine_dict(dic, fam or det.get("family"))
    mtz = KEY_REFINE_MTZ
    if not mtz:
        mtzs = sorted(glob.glob(os.path.join(d, "*.mtz")), key=os.path.getmtime)
        if mtzs:
            mtz = mtzs[-1]   # newest
            if len(mtzs) > 1:
                _status("multiple MTZs in %s; using newest (%s). Override with "
                        "cootvalent_set_refine(mtz=...)." % (d, os.path.basename(mtz)))
    return mtz, dic


def cv_key_propagate(do_refine=False):
    det = _detect()
    if det is None:
        return
    imol = det["_imol"]
    fam = _declarable(det)
    if fam is None:
        return
    prop = _resolve("propagate_covalent_ncs")
    if prop is None:
        _status("covalent-link.py not loaded"); return
    kwargs = dict(family=fam, do_refine=False)
    if do_refine:
        mtz, dic = _guess_refine_inputs(imol, det, fam)
        if not mtz or not dic:
            _status("Ctrl+U needs an MTZ + ligand dict; couldn't guess both. Set "
                    "them: cootvalent_set_refine(mtz='...', lig_dict='...'), retry.")
            return
        kwargs.update(do_refine=True, use_wrapper=True,
                      add_waters=KEY_REFINE_WATERS, ncyc=KEY_REFINE_NCYC,
                      mtz=mtz, lig_dict=dic, refine_ref_first=KEY_REFINE_REF_FIRST)
        _status("full refine using mtz=%s dict=%s ncyc=%d waters=%s%s"
                % (os.path.basename(mtz), os.path.basename(dic),
                   KEY_REFINE_NCYC, KEY_REFINE_WATERS,
                   " (refine-ref-first)" if KEY_REFINE_REF_FIRST else ""))
    try:
        r = prop(imol, det["warhead_cid"], det["cys_resno"], **kwargs)
        _status("propagated to %d covalent copy(ies)%s%s"
                % (r.get("n_copies", 0),
                   " + refined" if do_refine else "",
                   ("  -> " + r["refined_pdb"]) if r.get("refined_pdb") else ""))
    except Exception as e:
        _status("propagate failed: %s" % e)


# ---------------------------------------------------------------------------
# Analysis / QC helpers.
# ---------------------------------------------------------------------------
def _map_molecules():
    n = getattr(coot, "graphics_n_molecules", None)
    ok = getattr(coot, "is_valid_map_molecule", None)
    if not (n and ok):
        return []
    try:
        return [i for i in range(n()) if ok(i)]
    except Exception:
        return []


def _is_diff(i):
    try:
        return bool(coot.map_is_difference_map(i))
    except Exception:
        return False


def _diff_map():
    for i in _map_molecules():
        if _is_diff(i):
            return i
    return -1


def _twofofc_map():
    for i in _map_molecules():
        if not _is_diff(i):
            return i
    return -1


def _write_model_tmp(imol, tag):
    import tempfile
    p = os.path.join(tempfile.gettempdir(), "cv_%s_%d.pdb" % (tag, imol))
    coot.write_pdb_file(imol, p)
    return p


def _lig_atoms_from_pdb(path, comp):
    """{(chain,resno,ins): [(name,(x,y,z),bfac,element), ...]} for residues named comp."""
    res = {}
    for line in open(path):
        if line[:6] in ("ATOM  ", "HETATM") and line[17:20].strip() == comp:
            key = (line[21], line[22:26].strip(), line[26].strip())
            nm = line[12:16].strip()
            el = (line[76:78].strip() or nm[:1]).upper()
            try:
                b = float(line[60:66])
            except ValueError:
                b = 0.0
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            res.setdefault(key, []).append((nm, xyz, b, el))
    return res


def cv_best_cys(resno, reject_b_factor=1.4):
    """Rank the NCS chains carrying CYS <resno> and recommend one to build into.

    Heuristic (the covalent-workflow site-pick): reject high whole-chain mean-B
    protomers (mean-B > reject_b_factor x the lowest), then rank survivors by the
    INTEGRATED adjacent Fo-Fc density near the SG (sum of positive density in a
    1.6-4.5 A shell) -- NOT peak height, which misleads. Prints the ranking;
    returns the recommended chain id. Needs an Fo-Fc map loaded."""
    import itertools, math
    imol = _imol()
    if imol is None or imol < 0:
        _status("no model loaded"); return None
    diff = _diff_map()
    if diff < 0:
        _status("no Fo-Fc map loaded (an .mtz on the bcoot cmdline auto-makes one)")
        return None
    try:
        pdb = _write_model_tmp(imol, "bestcys")
    except Exception as e:
        _status("could not write model: %s" % e); return None
    sg, bsum, bcnt = {}, {}, {}
    for line in open(pdb):
        if line[:6] in ("ATOM  ", "HETATM"):
            resn = line[17:20].strip()
            if resn == "HOH":
                continue
            ch = line[21]
            try:
                b = float(line[60:66])
            except ValueError:
                b = 0.0
            bsum[ch] = bsum.get(ch, 0.0) + b
            bcnt[ch] = bcnt.get(ch, 0) + 1
            if (resn == "CYS" and line[22:26].strip() == str(int(resno))
                    and line[12:16].strip() == "SG"):
                sg[ch] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    if not sg:
        _status("no CYS %s SG found in any chain" % resno); return None
    rmsd = _cf("map_sigma")(diff)

    def dist(p, q):
        return math.sqrt(sum((p[i] - q[i]) ** 2 for i in range(3)))

    rows = []
    for ch, s in sorted(sg.items()):
        meanB = bsum[ch] / max(1, bcnt[ch])
        peak, n3, possum = -1e9, 0, 0.0
        for dx, dy, dz in itertools.product([i * 0.5 for i in range(-9, 10)], repeat=3):
            p = (s[0] + dx, s[1] + dy, s[2] + dz)
            r = dist(p, s)
            if r < 1.6 or r > 4.5:
                continue
            v = coot.density_at_point(diff, *p)
            peak = v if v > peak else peak
            if v > 3 * rmsd:
                n3 += 1
            if v > 0:
                possum += v
        rows.append({"chain": ch, "meanB": meanB, "peak": peak / rmsd,
                     "n3": n3, "possum": possum})
    minB = min(r["meanB"] for r in rows)
    survivors = sorted((r for r in rows if r["meanB"] <= minB * reject_b_factor),
                       key=lambda r: r["possum"], reverse=True)
    _status("Cys%s site ranking (Fo-Fc rmsd=%.3f):" % (resno, rmsd))
    for r in sorted(rows, key=lambda r: r["possum"], reverse=True):
        tag = "" if r in survivors else "   <- rejected (high B)"
        print("   chain %s: meanB=%.1f  adj Fo-Fc peak=%.1f sig  #>3sig=%d  "
              "sum(+)=%.1f%s" % (r["chain"], r["meanB"], r["peak"], r["n3"],
                                 r["possum"], tag))
    if not survivors:
        _status("all protomers look disordered; nothing recommended"); return None
    best = survivors[0]["chain"]
    if len(survivors) >= 2 and survivors[1]["possum"] > 0.85 * survivors[0]["possum"]:
        _status("recommend chain %s (close with %s -- eyeball both in density)"
                % (best, survivors[1]["chain"]))
    else:
        _status("recommend chain %s" % best)
    return best


def cv_validate(comp="LIG", imol=None, radius=3):
    """Objective fit quality for the ligand: real-space CC to the 2Fo-Fc map + an
    Fo-Fc difference-density check (heavy atoms in strong +/- density). Prints a
    per-copy summary; returns the results. Merge the ligand first."""
    if imol is None:
        imol = _imol()
    if imol is None or imol < 0:
        _status("no model loaded"); return None
    m2, diff = _twofofc_map(), _diff_map()
    if m2 < 0 and diff < 0:
        _status("no maps loaded"); return None
    try:
        res = _lig_atoms_from_pdb(_write_model_tmp(imol, "validate"), comp)
    except Exception as e:
        _status("could not read model: %s" % e); return None
    if not res:
        _status("no %s residue in model %d -- merge the ligand first?" % (comp, imol))
        return None
    rmsd = _cf("map_sigma")(diff) if diff >= 0 else 0.0
    _status("ligand fit quality (%s in model %d):" % (comp, imol))
    results = []
    for (ch, rn, ins), atoms in sorted(res.items()):
        heavy = [a for a in atoms if a[3] != "H" and not a[0].startswith("H")]
        cc = None
        if m2 >= 0:
            try:
                cc = coot.map_to_model_correlation_py(imol, [[ch, int(rn), ins]],
                                                      [], int(radius), m2)
            except Exception:
                cc = None
        neg = pos = 0
        for (nm, xyz, b, el) in heavy:
            if diff >= 0:
                v = coot.density_at_point(diff, *xyz)
                if v < -3 * rmsd:
                    neg += 1
                elif v > 3 * rmsd:
                    pos += 1
        meanb = sum(a[2] for a in heavy) / max(1, len(heavy))
        ccs = ("%.3f" % cc) if isinstance(cc, (int, float)) else "n/a"
        if isinstance(cc, (int, float)):
            verdict = "good" if cc >= 0.7 else ("weak" if cc >= 0.4 else "POOR")
        else:
            verdict = "?"
        print("   %s/%s: CC(2Fo-Fc)=%s  meanB=%.1f  Fo-Fc: %d atom(s) <-3sig, "
              "%d >+3sig  [%s]" % (ch, rn, ccs, meanb, neg, pos, verdict))
        results.append({"chain": ch, "resno": rn, "cc": cc, "neg": neg,
                        "pos": pos, "meanB": meanb, "verdict": verdict})
    _status("(CC >=0.7 good / 0.4-0.7 weak / <0.4 poor; -Fo-Fc = clash/wrong pose; "
            "+Fo-Fc = unmodelled/misfit)")
    return results


def cv_report(path=None, comp="LIG", snapshot=True):
    """Write a one-page covalent-build summary (markdown): loaded files, warhead
    S-C distances, and ligand fit quality (cv_validate). Optionally saves a PNG
    snapshot of the current view. Returns the report path."""
    imol = _imol()
    L = ["# cootvalent report", ""]
    L.append("## Loaded")
    for i in _model_molecules():
        L.append("- model %d: %s" % (i, _safe_molecule_name(i)))
    for i in _map_molecules():
        L.append("- map %d: %s" % (i, "Fo-Fc" if _is_diff(i) else "2Fo-Fc"))
    L.append("")
    L.append("## Ligand fit quality")
    vres = cv_validate(comp=comp, imol=imol)
    if vres:
        for r in vres:
            cc = ("%.3f" % r["cc"]) if isinstance(r["cc"], (int, float)) else "n/a"
            L.append("- %s/%s: CC(2Fo-Fc)=%s, meanB=%.1f, Fo-Fc(-/+ >3sig)=%d/%d [%s]"
                     % (r["chain"], r["resno"], cc, r["meanB"], r["neg"], r["pos"],
                        r["verdict"]))
    else:
        L.append("- (no %s residue found -- merge the ligand first)" % comp)
    L.append("")
    if path is None:
        d = _model_dir(imol)
        path = os.path.join(d, "cootvalent_report.md")
    snap = None
    if snapshot:
        snap = os.path.splitext(path)[0] + ".png"
        fn = _resolve("screendump_image") or _resolve("raster3d") or _resolve("screendump_tga")
        try:
            if fn:
                fn(snap)
                L.append("![covalent site](%s)" % os.path.basename(snap))
            else:
                snap = None
        except Exception:
            snap = None
    try:
        open(path, "w").write("\n".join(L) + "\n")
    except Exception as e:
        _status("could not write report: %s" % e); return None
    _status("wrote report -> %s%s" % (path, ("  (+ %s)" % snap) if snap else ""))
    return path


def _safe_molecule_name(i):
    try:
        return os.path.basename(coot.molecule_name(i)) or coot.molecule_name(i)
    except Exception:
        return "?"


def cv_omit_map(comp="LIG", mtz=None, ncyc=0):
    """Compute a ligand-OMIT difference map: delete <comp> from the model, run
    refmac (ncyc cycles; default 0 = phases only, a simple omit) against the data
    mtz, and load the Fo-Fc map -- the omitted ligand shows as unbiased positive
    difference density. mtz defaults to the newest .mtz in the model's directory
    and must be REFLECTION DATA (F/SIGF), not a map-coeff mtz. Needs CCP4/refmac5."""
    import tempfile
    imol = _imol()
    if imol is None or imol < 0:
        _status("no model loaded"); return None
    wd = tempfile.mkdtemp(prefix="cv_omit_")
    full = os.path.join(wd, "full.pdb")
    try:
        coot.write_pdb_file(imol, full)
    except Exception as e:
        _status("could not write model: %s" % e); return None
    omit = os.path.join(wd, "omit.pdb")
    ndel = 0
    with open(omit, "w") as o:
        for line in open(full):
            if line[:6] in ("ATOM  ", "HETATM") and line[17:20].strip() == comp:
                ndel += 1
                continue
            if line[:6] in ("LINK  ", "LINKR ") and comp in (line[17:20].strip(),
                                                             line[47:50].strip()):
                continue
            o.write(line)
    if ndel == 0:
        _status("no %s atoms to omit in model %d" % (comp, imol)); return None
    if mtz is None:
        mtz, _d = _guess_refine_inputs(imol, {})
    if not (mtz and os.path.exists(mtz)):
        _status("need a reflection-data mtz (got %r); pass mtz=..." % mtz); return None
    labin = None
    gl = _resolve("_guess_labin")
    if gl:
        try:
            labin = gl(mtz)
        except Exception:
            labin = None
    labin = labin or "FP=FP SIGFP=SIGFP FREE=FREER"
    keys = os.path.join(wd, "refmac.keys")
    open(keys, "w").write("LABIN %s\nMAKE HYDR NO\nNCYC %d\nEND\n" % (labin, int(ncyc)))
    out_pdb = os.path.join(wd, "omit_refmac.pdb")
    out_mtz = os.path.join(wd, "omit_refmac.mtz")
    cmd = ('export PYTHONNOUSERSITE=1; . "%s" >/dev/null 2>&1; '
           'refmac5 XYZIN "%s" HKLIN "%s" XYZOUT "%s" HKLOUT "%s" < "%s" '
           '> "%s/refmac.log" 2>&1'
           % (CCP4_SETUP, omit, mtz, out_pdb, out_mtz, keys, wd))
    _status("computing omit map (deleted %d %s atom(s); refmac ncyc=%d) ..."
            % (ndel, comp, ncyc))
    rc = subprocess.call(["bash", "-c", cmd])
    if rc != 0 or not os.path.exists(out_mtz):
        tail = ""
        try:
            tail = open(os.path.join(wd, "refmac.log")).read()[-800:]
        except Exception:
            pass
        _status("refmac failed (rc=%s). tail:\n%s" % (rc, tail)); return None
    try:
        d = coot.make_and_draw_map(out_mtz, "DELFWT", "PHDELWT", "", 0, 1)
        coot.make_and_draw_map(out_mtz, "FWT", "PHWT", "", 0, 0)
    except Exception as e:
        _status("omit map computed but load failed: %s (%s)" % (e, out_mtz)); return None
    _status("omit map loaded (Fo-Fc = map %s); the omitted %s should sit in "
            "positive density. Validate with cv_validate()." % (d, comp))
    return d


# ---------------------------------------------------------------------------
# Console entry points (the reliable interface on bandicoot). These are bare
# names in the shared startup namespace, so call them directly in the console.
# ---------------------------------------------------------------------------
def cv_declare():
    """Auto-detect the placed warhead and declare the covalent link."""
    return cv_key_declare()


def cv_propagate():
    """Declare + propagate the covalent ligand to every NCS copy."""
    return cv_key_propagate(False)


def cv_full():
    """Propagate + refine via refmac.sh (targeted quick refine: ncyc=6, no water
    picking by default; tune with cootvalent_set_refine(ncyc=..., add_waters=...))."""
    return cv_key_propagate(True)


# ---------------------------------------------------------------------------
# CCP4 tool shims -- run external programs OUT OF PROCESS (so they can't freeze
# the bcoot GUI the way the in-app Find Ligands can) and load the result back.
# ---------------------------------------------------------------------------
def _find_bin(name, env_names=(), globs=()):
    """Locate an executable: explicit env vars -> PATH -> CCP4 bin -> glob(newest)."""
    for e in env_names:
        v = os.environ.get(e)
        if v and os.path.exists(v):
            return v
    for d in os.environ.get("PATH", "").split(os.pathsep):
        p = os.path.join(d, name)
        if os.path.exists(p):
            return p
    ccp4bin = os.path.dirname(CCP4_SETUP) if CCP4_SETUP else ""
    if ccp4bin:
        p = os.path.join(ccp4bin, name)
        if os.path.exists(p):
            return p
    for pat in globs:
        hits = sorted(glob.glob(pat), reverse=True)
        if hits:
            return hits[0]
    return None


def _model_pdb_path(imol):
    """On-disk PDB for a loaded model: its own file if present, else write a temp."""
    try:
        nm = coot.molecule_name(imol)
    except Exception:
        nm = ""
    if nm and os.path.isfile(nm) and nm.lower().endswith((".pdb", ".ent")):
        return nm
    import tempfile
    p = os.path.join(tempfile.gettempdir(), "cv_model_%d.pdb" % imol)
    try:
        coot.write_pdb_file(imol, p)
        return p
    except Exception:
        return None


def _run_ccp4(argv, cwd=None, timeout=1800):
    """Run argv under a sourced CCP4 env; return (returncode, combined_output)."""
    q = " ".join('"%s"' % a for a in argv)
    cd = 'cd "%s" && ' % cwd if cwd else ""
    cmd = '. "%s" >/dev/null 2>&1; %sexec %s' % (CCP4_SETUP, cd, q)
    p = subprocess.Popen(["bash", "-c", cmd], stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT)
    out, _ = p.communicate(timeout=timeout)
    return p.returncode, out.decode("utf-8", "ignore")


def cv_dimple(mtz=None, pdb=None, libin=None, outdir=None):
    """CCP4 DIMPLE: MR/rigid-body + restrained refine, then load final.pdb + maps.

    mtz = REFLECTION DATA mtz (F/SIGF or intensities), NOT a refmac map-coeff mtz.
    pdb = starting model (defaults to the loaded model). Both default from the
    loaded model's directory (newest .mtz) when omitted."""
    dimple = _find_bin("dimple", ("DIMPLE_BIN", "COOTVALENT_DIMPLE"),
                       ("/Applications/ccp4-*/bin/dimple",))
    if not dimple:
        _status("dimple not found; set $DIMPLE_BIN or install CCP4."); return None
    imol = _imol()
    if pdb is None:
        pdb = _model_pdb_path(imol) if (imol is not None and imol >= 0) else None
    if mtz is None:
        mtz, _d = _guess_refine_inputs(imol, {})
    if not (pdb and os.path.exists(pdb)):
        _status("need a readable starting pdb (got %r)" % pdb); return None
    if not (mtz and os.path.exists(mtz)):
        _status("need a reflection-data mtz (got %r); pass mtz=..." % mtz); return None
    if outdir is None:
        base = os.path.splitext(os.path.basename(pdb))[0]
        outdir = os.path.join(os.path.dirname(os.path.abspath(pdb)), "dimple_" + base)
    argv = [dimple]
    if libin:
        argv += ["--libin", libin]
    argv += [mtz, pdb, outdir]
    _status("running dimple (may take minutes) -> %s" % outdir)
    try:
        rc, out = _run_ccp4(argv)
    except Exception as e:
        _status("dimple failed to run: %s" % e); return None
    final_pdb = os.path.join(outdir, "final.pdb")
    final_mtz = os.path.join(outdir, "final.mtz")
    if not os.path.exists(final_pdb):
        _status("dimple produced no final.pdb (rc=%s). tail:\n%s" % (rc, out[-600:]))
        return None
    mimol = coot.read_pdb(final_pdb)
    if os.path.exists(final_mtz):
        try:
            coot.auto_read_make_and_draw_maps(final_mtz)
        except Exception:
            pass
    _status("dimple done: loaded final.pdb (mol %s) + maps from %s" % (mimol, outdir))
    return mimol


def _built_lig_molecule(comp="LIG"):
    """A separate (unmerged) ligand molecule by name match, else None."""
    for i in _model_molecules():
        try:
            nm = coot.molecule_name(i)
        except Exception:
            nm = ""
        base = os.path.basename(nm) if nm else ""
        if comp.upper() in nm.upper() and not base.lower().endswith(
                (".pdb", ".ent", ".cif", ".mmcif")):
            return i
    return None


def cv_find_ligand(ligand_pdb=None, lig_dict=None, mtz=None, f="FWT", phi="PHWT",
                   sigma=2.0, flexible=True, clusters=10, protein_pdb=None):
    """Blind ligand search via `findligand` run OUT OF PROCESS (won't freeze bcoot
    like the in-GUI Find Ligands). Writes the protein + ligand to a temp dir,
    searches the map (f/phi columns), and loads the top fitted solutions.

    For an unmodelled/covalent ligand prefer the Fo-Fc columns:
        cv_find_ligand(f="DELFWT", phi="PHDELWT")
    ligand_pdb defaults to a built LIG molecule; protein/mtz/dict are guessed from
    the loaded model + its directory."""
    fl = _find_bin("findligand", ("FINDLIGAND_BIN", "COOTVALENT_FINDLIGAND"),
                   ("/Applications/bandicoot-*/bin/findligand",
                    "/Applications/ccp4-*/bin/findligand"))
    if not fl:
        _status("findligand not found; set $FINDLIGAND_BIN."); return None
    import tempfile
    work = tempfile.mkdtemp(prefix="cv_findligand_")
    imol = _imol()
    prot = protein_pdb
    if prot is None:
        if imol is None or imol < 0:
            _status("no protein model loaded"); return None
        prot = os.path.join(work, "protein.pdb")
        try:
            coot.write_pdb_file(imol, prot)
        except Exception as e:
            _status("could not write protein pdb: %s" % e); return None
    if ligand_pdb is None:
        lm = _built_lig_molecule()
        if lm is None:
            _status("no ligand_pdb given and no built LIG molecule found "
                    "(build one with cv_build_at_cys first)"); return None
        ligand_pdb = os.path.join(work, "ligand.pdb")
        try:
            coot.write_pdb_file(lm, ligand_pdb)
        except Exception as e:
            _status("could not write ligand pdb: %s" % e); return None
    if lig_dict is None or mtz is None:
        gm, gd = _guess_refine_inputs(imol, {})
        if lig_dict is None:
            lig_dict = gd
        if mtz is None:
            mtz = gm
    if not (mtz and os.path.exists(mtz)):
        _status("need an mtz with %s/%s columns (got %r); pass mtz=..." % (f, phi, mtz))
        return None
    argv = [fl, "--pdbin", prot, "--hklin", mtz, "--f", f, "--phi", phi,
            "--clusters", str(int(clusters)), "--sigma", str(sigma)]
    if lig_dict and os.path.exists(lig_dict):
        argv += ["--dictionary", lig_dict]
    if flexible:
        argv += ["--flexible"]
    argv += [ligand_pdb]
    _status("running findligand out of process (f=%s phi=%s sigma=%s)..." % (f, phi, sigma))
    try:
        rc, out = _run_ccp4(argv, cwd=work, timeout=1200)
    except Exception as e:
        _status("findligand failed to run: %s" % e); return None
    inputs = {"protein.pdb", "ligand.pdb"}
    sols = [p for p in sorted(glob.glob(os.path.join(work, "*.pdb")))
            if os.path.basename(p) not in inputs]
    loaded = []
    for s in sols:
        try:
            loaded.append(coot.read_pdb(s))
        except Exception:
            pass
    if not loaded:
        _status("findligand found no solutions (rc=%s). Try a lower sigma, or "
                "f=DELFWT/phi=PHDELWT. tail:\n%s" % (rc, out[-600:]))
    else:
        _status("findligand: loaded %d solution(s) %s -- pick the best in density."
                % (len(loaded), loaded))
    return loaded


# Keys are DELIBERATELY NOT bound automatically. This bandicoot build has
# compiled-in native accelerators that intercept keys before Python (observed:
# L = go-to-ligand, Ctrl+R = rock, Ctrl+D = DELETE), some destructive, and they
# aren't discoverable from Python -- so auto-binding risks silent shadowing or
# worse. Use the console functions above, or opt in explicitly to a key you
# have confirmed is free with cootvalent_bind_keys(...).
_KNOWN_NATIVE = {
    "l", "L", "Control_l", "Control_r", "Control_d", "Control_w",
    "Control_f", "Control_b", "Control_c", "Control_m", "Control_s",
    "Control_q", "Control_z",
}


def cootvalent_bind_keys(declare=None, propagate=None, full=None):
    """Opt in to key bindings, e.g.
        cootvalent_bind_keys(propagate="Control_p", full="Control_u")
    Only binds the keys you pass. Warns on keys known to be grabbed natively.
    Test a candidate first (worst case a free key just does nothing):
        add_key_binding("t", "Control_o", lambda: print("fired"))
    """
    akb = _resolve("add_key_binding")
    if akb is None:
        print("[cootvalent] add_key_binding unavailable; use the console "
              "functions cv_declare() / cv_propagate() / cv_full().")
        return
    plan = [(declare, "declare", cv_key_declare),
            (propagate, "propagate", lambda: cv_key_propagate(False)),
            (full, "full refine", lambda: cv_key_propagate(True))]
    for key, label, thunk in plan:
        if not key:
            continue
        if key in _KNOWN_NATIVE:
            print("[cootvalent] refusing %r for %s -- it's grabbed by Coot "
                  "natively (may be destructive). Pick another key." % (key, label))
            continue
        try:
            akb("Cootvalent: " + label, key, thunk)
            print("[cootvalent] bound %s -> %s" % (key, label))
        except Exception as e:
            print("[cootvalent] could not bind %r: %s" % (key, e))


print("[cootvalent] loaded. Workflow: build -> fit -> merge -> declare -> refine.")
print("[cootvalent]   cv_help()  = full cheat-sheet    cv_status()  = where am I + next step")
print("[cootvalent]   cv_build_at_cys(smiles, chain, resno) then cv_declare() / cv_propagate() / cv_full().")
print("[cootvalent] keys are OFF by default on this build (native accelerators "
      "can shadow/destroy). Opt in with cootvalent_bind_keys(propagate='Control_o', ...).")
