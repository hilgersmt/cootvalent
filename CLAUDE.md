# CLAUDE.md — cootvalent

Portable project context for Claude Code. This file clones with the repo and is
auto-loaded, so it — not machine-local `~/.claude` memory — is the source of
truth when working on cootvalent on **any** machine (e.g. after moving dev to the
PyKeko machine).

## What this is

**cootvalent** — pure-Python Coot/bandicoot extensions for **covalent-ligand
crystallography**: detect a Cys–warhead bond, build the *reacted* ligand from
SMILES, declare a refmac-ready link (link CIF + LINK/LINKR + `_struct_conn`),
propagate to NCS copies, and refine to a canonical S–C distance.

- Repo: `github.com/hilgersmt/cootvalent`, branch `main` (a standalone project;
  transferred out of the `pykeko` org 2026-08-14, so `github.com/pykeko/cootvalent`
  now redirects here).
- GH account: **`hilgersmt`** (renamed from `3viil`, which now 404s; `gh auth
  status` may show a stale `3viil` label — `gh api user` confirms `hilgersmt`).
- Sibling project: **PyKeko** (`github.com/pykeko`, Moorhen/Electron/TS) — the
  origin of the covalent mechanism. cootvalent is the native-Coot port. They are
  **parallel implementations in different stacks**, kept in sync via shared data
  (see "Shared chemistry registry").

## Layout

| File | Role |
|---|---|
| `covalent-detect.py` | warhead family detection (bond-graph + measured geometry; RDKit under ccp4-python) |
| `covalent-link.py` | link CIF + mod1/mod2, LINK/LINKR + `_struct_conn`, refmac handoff, **NCS propagation** (gemmi) |
| `cootvalent-keys.py` | reacted-SMILES transforms (`_REACT_RXN`) + `cv_*` console orchestration |
| `ligand-from-smiles.py` | SMILES → acedrg dict → place + jiggle-fit |
| `cootvalent-mcp-bridge.py` / `cootvalent_mcp_server.py` | drive a live GUI bcoot from an MCP client (file-queue bridge) |
| `bcoot` + `install-bcoot-cli.sh` | launcher that loads `.mtz`/`.cif`/`.map` from the CLI (see below) |
| `cov-links/` | **shared, stack-neutral chemistry registry** — see its README |
| `install.sh` | copies the `.py` extensions into `~/.coot-preferences/` |

## Console workflow (bandicoot has no reliable menus/keys)

`cv_best_cys(resno)` (recommend the chain) → `cv_build_at_cys(ligand, chain, resno,
family=...)` (reacts → builds the covalent-product geometry) → **fit in the GUI** →
`cv_warhead_dist()` → `cv_merge_ligand()` → `cv_declare()` → `cv_propagate()` /
`cv_full()` (propagate + refmac `-W` waters) → `cv_validate()` / `cv_omit_map()`.
Real-space refine (RSR) **cannot** make the covalent bond or change bond order —
only refmac (`cv_full`) does. `cv_help([topic])` = cheat-sheet; `cv_status()` =
where-am-I + next step.

**Refine strategy:** `cv_full` **defaults** to refine-ref-first — refmac-refine the
*reference* copy alone, propagate that refined pose to the other NCS chains, then
refine all (cleaner templates; A/B tested +0.02-0.03 real-space CC per copy, biggest
gain on the reference/well-ordered copies). Costs one extra refmac pass; opt out for
speed with `cootvalent_set_refine(refine_ref_first=False)`. It is a **targeted ligand
refine**, so it runs a quick pass — **`ncyc=6`, no water picking** — not a full polish.
Tune per session: `cootvalent_set_refine(ncyc=…, add_waters=True)` (e.g. more cycles
or waters for a final refinement); waters are only picked on the final all-copies pass,
never the ref-first intermediate. RSR/refmac details in the covalent bond come from the
link CIF (`SG-Cb` target per family), not keywords.

**`ligand` input** (all end up REACTED to the covalent product): a SMILES string; a
`.smi` path; a `.cif` dict (SMILES derived from it, stereo from 3D, then reacted;
verbatim `get_monomer` only if derivation fails); or `None` to auto-detect a `.smi`
then `.cif` in the WD.

**Refinement dict is guarded** (`_guess_refine_inputs` / `_prep_refine_dict`): the
dict `cv_full` refines against is validated before use. An **unreacted** dict for an
sp2 warhead — a C≡C **TRIPLE** bond where the reacted product is a vinyl — is
**refused** (it would pin the warhead linear and shove the β-substituent, e.g. a
warhead methyl, into empty density); set the reacted dict with
`cootvalent_set_refine(lig_dict=...)`. A dict that **bundles its own covalent
link/mod** (some vendor/AceDRG covalent CIFs carry `data_link_`/`data_mod_`) is
auto-copied to a **monomer-only** dict, since cootvalent supplies the link and two
link systems make refmac abort (`mod ... not found in the list of modifications`).
Prefer a SMILES/`.smi` at build time so cootvalent generates a clean reacted monomer
dict itself and neither trap can bite.

**Other CCP4 helpers** (out-of-process, won't freeze bcoot): `cv_find_ligand()`
(blind search via `findligand`), `cv_dimple()` (DIMPLE), `cv_report()` (summary +
snapshot). Do NOT use Coot's in-GUI Find Ligands on a big flexible ligand.

Site selection when a Cys has NCS copies: `cv_best_cys(resno)` — reject high
**whole-chain mean B**, then rank by **integrated adjacent Fo-Fc density** (sum >3σ
within ~1.6–4.5 Å of the SG), NOT peak height. Surfaces a shortlist if close; the
human fits the density.

## Watching / driving (monitoring + control)

Control is via the MCP bridge (this agent). To **watch live**, the bridge appends a
timestamped transcript to `~/.cootvalent_mcp/transcript.log` (and echoes to bcoot's
stdout) — `tail -f` it. **`bcoot-console [--with-claude] [DIR] [bcoot args…]`**
(macOS/iTerm2, in `~/bin`) opens a window with a transcript pane + bcoot (+ optional
`claude --resume` pane, which runs in the **invocation dir** since Claude Code
history is per-directory — launch it from the session's project dir to resume that
session). bandicoot's in-GUI Python console is stubbed, so the terminal/transcript
is the reliable monitor. One bcoot + one agent at a time (queue has no lock).

## Warhead families — source of truth is `cov-links/families.json`

Do **not** hardcode family geometry/ids/SMARTS. F1 acrylamide, F2 ynamide, F3
α-halo-acetamide (incl. **CFA**, α-F retained), F4 epoxide, F5 maleimide, F6
reversible carbonyl. Currently `covalent-link.py` `FAMILIES` and `cootvalent-keys.py`
`_REACT_RXN` hardcode this — Phase 2 replaces them with `cov-links/loader.py`.

## Shared chemistry registry (`cov-links/`)

The covalent chemistry is **data**, and it drifted between cootvalent (Python
literals) and PyKeko (`cov-links/*.cif` + `index.json`). `cov-links/families.json`
is the reconciled single source (PyKeko's validated geometry + cootvalent's
reacted-SMARTS + CFA). Migration phases are in `cov-links/README.md`. End goal:
promote `cov-links/` to a standalone `cov-links` repo submoduled by both.

## bcoot CLI wrapper

`bcoot` is a launcher (installed by `install-bcoot-cli.sh`, replacing the
`bcoot → coot` symlink) that routes CLI file types: `.mtz` → auto 2Fo-Fc + Fo-Fc,
`.cif` → ligand dict, `.map/.mrc/.ccp4` → density, coords/flags pass through.
`BCOOT_CLI_DEBUG=1 bcoot …` prints the rewritten argv without launching.
The MCP bridge can be auto-armed by appending `cootvalent_mcp_start()` to the
installed `cootvalent-mcp-bridge.py` (single-instance only — the queue has no
cross-process lock; run one bcoot at a time).

## cootvalent ↔ PyKeko sync status

- **PyKeko → cootvalent:** validated per-family sp³ geometry (F3 110°, F4 110°,
  F5 112°, F6 109°, F6 1.83 Å) — lands automatically via the registry; un-gate
  F4/F5/F6 in `DECLARABLE` (CIFs already exist).
- **cootvalent → PyKeko:** **NCS propagation** (PyKeko lacks it entirely) and
  **CFA / α-F retention + real-structure validation** (7XAR/5Y25/9BSI). Post-refine
  water picking (`-W`) is a minor extra.
- Reconciled dict ids: F4 `CYS-EPX` (was `CYS-EPO`), F6 `CYS-RVC` (was `CYS-KET`).

## Validation manifest

F1: 5P9J, 5P9I, 6JX0 · F2: 8FD9, 8FF0 · F3/CFA: 7XAR (Mpro), 5Y25 (EGFR), 9BSI ·
F4/F5/F6: unvalidated (AceDRG geometry only; F6 especially risky — reversible,
poly-carbonyl SMARTS can match the wrong C=O).

## Machine portability — no source edits needed

External paths resolve automatically via `cvpaths.py`: **env override →
auto-detect (newest `/Applications/ccp4-*` and `bandicoot-*`) → hardcoded
default**. On a new machine, if CCP4/bandicoot live under `/Applications`
everything is found; otherwise export one env var. No editing source.

Env overrides:
- `COOTVALENT_CCP4_SETUP` / `COOTVALENT_CCP4_PYTHON` — CCP4 setup script /
  ccp4-python (also honours `$CCP4`, `$CLIBD_MON`, `$COOT_PREFIX`).
- `COOTVALENT_MON_ROOT` — extra monomer-library root (prepended to the search).
- `COOTVALENT_REFMAC_SH` — refmac.sh wrapper (else `~/bin/refmac.sh` →
  `~/xtal/refmac.sh` → PATH).
- `COOTVALENT_COVLINKS` — cov-links registry dir (else `~/.coot-preferences/cov-links`).
- `COOTVALENT_DIR` — dir holding `cvpaths.py` (else `~/.coot-preferences`).

The `bcoot` wrapper and `install-bcoot-cli.sh` already auto-detect the bandicoot
bin independently. Still worth a glance on a new box: stable dicts at
`~/bin/cootvalent_dicts/`, and the MCP server path in your `mcp.json`
(`~/bin/cootvalent_mcp_server.py`).

## Gotchas

- **Bandicoot ships without `coot_python`** (stubbed menus/dialogs) and has
  compiled-in native key accelerators that can shadow/destroy keys — so no keys
  are auto-bound; the console `cv_*` functions are the reliable interface.
- **Headless Coot reports `n_atoms()==0`** — the detector dumps to PDB and reads
  atoms back; bond orders come from the monomer dict (`_chem_comp_bond`), not CONECT.
- **RDKit only via ccp4-python** — Coot's own Python lacks it; detection/reaction/
  gemmi run as ccp4-python subprocesses.
- **Do NOT use Coot `execute_ligand_search` (blind Find-Ligands) on large flexible
  covalent ligands** — it floods with noise clusters and freezes bcoot behind a
  modal dialog (beachball, needs `kill -9`). Use `cv_build_at_cys` + a human fit,
  or `cv_find_ligand()` (out-of-process `findligand`, won't freeze the GUI).
- **Some Coot API fns are BARE-only, not `coot.<name>` attributes** — on bandicoot
  `map_sigma`, `molecule_centre`, `rotation_centre` (and others) exist only as bare
  names, so `coot.map_sigma(...)` raises `AttributeError`. When adding code, resolve
  via `_cf(name)` (`getattr(coot,name) or _resolve(name)`), not `coot.<name>`.
- **Running an external python from bcoot needs a clean environment** — bcoot sets
  `PYTHONHOME`/`PYTHONPATH` for its bundled interpreter, which break an anaconda/ccp4
  python. The RDKit/gemmi workers avoid this by sourcing the CCP4 setup in a
  `bash -c` (which resets the env) before `exec ccp4-python` (see `_reacted_smiles`,
  `_smiles_from_cif`).
- **`map_to_model_correlation_py` radius arg is an int** (unsigned short) — passing
  a float (e.g. `1.5`) raises TypeError; `cv_validate` casts `int(radius)`.
- **sp2 warhead β-substituent side is density-driven, not restrained** — the link
  builder deliberately omits the `SG-Cb-Cg` angle for vinyl thioethers (`F["kind"]
  == "sp2"`). Restraining it (alongside `SG-Cb-Ca` + the vinyl plane) rigidly pins
  Cg — e.g. a warhead methyl — to one sp2 vertex and overrides the map. In-plane
  geometry still forces a sane angle; which side Cg sits on comes from the fit +
  density. So **seat the whole warhead during the human fit** (Cb ~1.8 Å off the SG,
  the β-substituent into its density) — a *collapsed* start (Cb sitting on the SG)
  makes refmac rebuild the warhead from scratch and can flip Cg to the wrong side.
- **`cv_full` source model is the one it detects a link on** — with several models
  each carrying a `LIG`, the pick is ambiguous. Keep a single source model (or close
  stale refined copies) so it refines/propagates from the intended one.
