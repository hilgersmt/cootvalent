# cootvalent-help.py -- in-console help + a state-aware status/next-step nudge.
#
# On bandicoot the console is the interface (no reliable menus/keys), so this
# module keeps the cootvalent functions and the workflow order one call away.
# Coot sources ~/.coot-preferences/*.py at startup; this file sorts BEFORE
# cootvalent-keys.py, but cv_help()/cv_status() resolve everything at CALL time,
# so the cv_* functions they mention are defined by the time you call them.
# ASCII-only.

import os, coot

_WORKFLOW = "build -> (fit by hand) -> merge -> declare -> refine/propagate"

_CV_HELP_MAIN = """
cootvalent -- covalent-ligand workflow (bandicoot console)
==========================================================
Order:  %s

  cv_build_at_cys(ligand, chain, resno[, family="F2"])
                         build the REACTED ligand at a Cys (family F1-F6). ligand =
                         a SMILES, a .smi/.cif path, or None to auto-detect a
                         .smi/.cif in the working dir
  <fit>                  drag/orient the ligand in the GUI so the warhead C sits
                         ~1.8 A from the Cys SG in density
  cv_warhead_dist()      report the closest ligand-C <-> Cys-SG distances
  cv_merge_ligand()      merge the fitted ligand into the protein molecule
  cv_declare()           auto-detect the warhead + declare the covalent link
  cv_propagate()         declare + copy the ligand to every NCS-equivalent Cys
  cv_full()              propagate + refmac refine (-W waters)

  Utilities
  cv_status()            where am I in the workflow + the suggested next call
  cv_best_cys(resno)     rank NCS chains for a Cys (whole-chain B + adjacent Fo-Fc)
                         and recommend which one to build into
  cv_validate([comp])    ligand fit quality: real-space CC + Fo-Fc difference check
  cv_omit_map([comp])    ligand-omit Fo-Fc map (delete comp, refmac, reload) -- unbiased
  cv_report([comp])      one-page summary (loaded files, distances, fit) + snapshot
  cv_find_ligand(...)    blind ligand search via CCP4 `findligand` (out-of-process
                         -- won't freeze bcoot like the in-GUI Find Ligands)
  cv_dimple(mtz, pdb)    CCP4 DIMPLE (MR/rigid-body + restrained refine), loads result
  cv_clear_ligands()     remove built LIG copies (reset after a messy attempt)
  cootvalent_set_refine(mtz=, lig_dict=)   pin the refine inputs (else auto-guessed)

  Detail:  cv_help("build"|"fit"|"declare"|"refine"|"find"|"families"|"keys"|"all")
""" % _WORKFLOW

_CV_HELP_TOPICS = {
    "build": """
cv_build_at_cys(ligand, chain, resno, name="LIG", family="F2")
  ligand may be:
    - a SMILES string                       (reacted per family, then acedrg)
    - a .smi file path                      (SMILES read from it, then reacted)
    - a .cif restraint dictionary path      (SMILES derived from the dict, then
                                             reacted; verbatim only if that fails)
    - None                                  (auto-detect a .smi, then .cif, in the WD)
  Every source ends up REACTED to the covalent product for the family, so you fit
  the correct sp2/sp3 geometry -- including .cif (its 3D dict -> SMILES -> reacted).
  Places the ligand near <chain>/<resno> SG as a SEPARATE (unmerged) molecule.
  family: F1 acrylamide, F2 ynamide (default), F3 alpha-halo-acetamide (incl CFA),
          F4 epoxide, F5 maleimide, F6 reversible carbonyl. family=None: build as-is.
  Next: fit it in the GUI (see cv_help("fit")), then cv_merge_ligand().
""",
    "fit": """
Fitting (the one manual step -- no reliable auto-fit on bandicoot)
  Point/drag the built ligand so the warhead carbon is ~1.8 A from the Cys SG,
  in density. Real-space refine to settle it. Check with cv_warhead_dist().
  Do NOT use Coot's in-GUI "Find Ligands" on a big flexible ligand -- it can
  freeze bcoot. For a blind search use cv_find_ligand() (runs out-of-process).
""",
    "declare": """
cv_declare()   (also cv_propagate(), cv_full())
  Auto-detects the placed warhead (ligand C 1.2-2.6 A from a CYS SG) and declares
  the covalent link: writes a refmac-ready link CIF + LINK/LINKR + _struct_conn.
  Requires the ligand already MERGED into the protein (cv_merge_ligand()).
  cv_propagate() also copies to every NCS Cys; cv_full() then refmac-refines.
""",
    "refine": """
Refinement
  cv_full()                       propagate + refmac (via refmac.sh, -W waters)
  cv_dimple(mtz, pdb)             CCP4 DIMPLE end-to-end (MR/rigid-body + refine)
  cootvalent_set_refine(mtz=, lig_dict=)   pin inputs if the auto-guess is wrong
  RSR (Coot real-space refine) canNOT make the S-C bond or change bond order --
  only refmac (cv_full / dimple) does.
""",
    "find": """
cv_find_ligand(ligand_pdb=None, lig_dict=None, mtz=None, f="FWT", phi="PHWT",
               sigma=2.0, flexible=True, clusters=10)
  Blind ligand fit via CCP4 `findligand` as a SUBPROCESS (no GUI freeze). Writes
  the current protein + the ligand to a temp dir, runs the search against the map
  (f/phi columns), and loads the top fitted solutions for you to pick.
  For a covalent ligand, prefer the Fo-Fc map columns (DELFWT/PHDELWT).
""",
    "families": """
Warhead families (single source of truth: cov-links/families.json)
  F1 acrylamide (sat. thioether)     F2 ynamide (vinyl thioether)
  F3 alpha-halo-acetamide (SN2; incl CFA -- Cl leaves, alpha-F retained)
  F4 epoxide (beta-OH thioether)     F5 maleimide (thiosuccinimide)
  F6 reversible ketone/aldehyde (hemithioketal; risky -- check the built ligand)
""",
    "keys": """
Keys are OFF by default: this bandicoot build has native accelerators that can
shadow/destroy custom keys. Opt in to a confirmed-free key with
  cootvalent_bind_keys(propagate="Control_o", full="Control_u")
Otherwise just call the cv_* functions in the console (or drive them over MCP).
""",
}


def cv_help(topic=None):
    """Print the cootvalent console cheat-sheet, or a topic:
    cv_help("build"|"fit"|"declare"|"refine"|"find"|"families"|"keys"|"all")."""
    if topic is None:
        print(_CV_HELP_MAIN)
        return
    t = str(topic).strip().lower()
    if t == "all":
        print(_CV_HELP_MAIN)
        for k in ("build", "fit", "declare", "refine", "find", "families", "keys"):
            print(_CV_HELP_TOPICS[k])
        return
    body = _CV_HELP_TOPICS.get(t)
    if body is None:
        print("[cootvalent] no help topic %r. Try: %s"
              % (topic, ", ".join(sorted(_CV_HELP_TOPICS))))
        return
    print(body)


def _has_lig_residue(imol):
    """Best-effort: does model <imol> contain a LIG residue (merged ligand)?"""
    try:
        for ch in coot.chain_ids_py(imol) if hasattr(coot, "chain_ids_py") else []:
            n = coot.chain_n_residues(ch, imol)
            for s in range(n):
                rn = coot.seqnum_from_serial_number(imol, ch, s)
                ins = coot.insertion_code_from_serial_number(imol, ch, s)
                if coot.resname_from_serial_number(imol, ch, s) == "LIG":
                    return (ch, rn)
    except Exception:
        pass
    return None


def cv_status():
    """Report the current cootvalent state + the suggested next step."""
    try:
        models, maps, lig_mol = [], [], None
        n = coot.graphics_n_molecules()
        for i in range(n):
            if coot.is_valid_model_molecule(i):
                nm = coot.molecule_name(i)
                models.append((i, os.path.basename(nm)))
                if lig_mol is None and "LIG" in nm.upper() and "." not in nm.split("/")[-1]:
                    lig_mol = i
            elif coot.is_valid_map_molecule(i):
                diff = coot.map_is_difference_map(i)
                maps.append((i, "Fo-Fc" if diff else "2Fo-Fc"))
        print("[cootvalent] status: %d model(s), %d map(s)." % (len(models), len(maps)))
        for i, nm in models:
            print("   model %d: %s" % (i, nm))
        for i, kind in maps:
            print("   map   %d: %s" % (i, kind))

        merged = None
        for i, _ in models:
            merged = _has_lig_residue(i)
            if merged:
                break
        # suggest next step
        if not models:
            nxt = "load a model (bcoot model.pdb data.mtz ligand.cif)"
        elif not maps:
            nxt = "load a map (an .mtz on the command line auto-makes 2Fo-Fc + Fo-Fc)"
        elif merged:
            nxt = "cv_declare()  (a LIG residue is merged at %s/%s)" % merged
        elif lig_mol is not None:
            nxt = ("fit LIG (mol %d) in density so the warhead is ~1.8 A from the "
                   "SG, then cv_merge_ligand()" % lig_mol)
        else:
            nxt = "cv_build_at_cys(smiles, chain, resno) to build the ligand"
        print("[cootvalent] next: %s" % nxt)
        print("[cootvalent] (cv_help() for the full cheat-sheet)")
    except Exception as e:
        print("[cootvalent] cv_status failed: %r  (try cv_help())" % (e,))
