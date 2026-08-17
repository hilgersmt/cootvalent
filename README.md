# Cootvalent

**Automated SMILES-to-fitted-covalent-ligand workflows for Coot 0.9** on MacOS
([bandicoot](https://github.com/fraser-lab/bandicoot) - but it might
also work on other Coot ≤ 0.9.x installations with a Python console). Pure-Python 
Coot extensions that run in the Bandicoot console, but are most easily run using 
the bundled Claude MCP.

Cootvalent is meant to be a time-saver for those that routinely work with Cysteine-targeting covalent
compounds. Derived from the covalent ligand fitting tools developed in [PyKeko](https://github.com/pykeko).

## Workflow

From a ligand description (SMILES or CIF) to a refined, NCS-propagated covalent adduct in a few 
steps — only one of which is manual:

1. **Chemistry-aware build.** The warhead is *reacted in silico* to its covalent
   product before building — e.g. an acrylamide's C=C or an ynamide's C≡C becomes
   the saturated / vinyl thioether.
2. **Approximate site fit.** You indicate the reactive cysteine (residue number), then Cootvalent
   determines which NCS chain to begin with, if more than one (using chain's mean B-factor and
   Cysteine-adjacent difference density) and drops the ligand next to that Cysteine.
4. **Manual fitting to the density** *__(the only manual step)__*. Drag/rotate the ligand
   so that the warhead atom to be bonded is the one closest to the Cysteine γ-sulfur.
   (Density searches with large, flexible ligands tend to be unreliable, so this
   is best done by the user.)
5. **Bond declaration → REFMAC → NCS propagation → REFMAC.** The Cys–warhead bond is deduced, an
   appropriate CIF restraint file generated, the first copy of the ligand is refined with REFMAC,
   and then copies of it are propagated to the equivalent Cysteines in the other NCS copies. A
   final round of REFMAC is then run to improve all copies of the ligand.

## Menu items (Cootvalent →)

| Item | What it does |
|---|---|
| **Ligand from SMILES…** | SMILES → acedrg dict → place at pointer + jiggle-fit into density |
| **Find in density (blind search)…** | native Fo−Fc cluster search over the whole map, σ knob, returns all clusters to pick |
| **Declare covalent link…** | Cys-SG ↔ warhead-carbon: emits refmac-ready link CIF + LINK/LINKR + `_struct_conn`, spawns external refmac5 |
| **Auto-detect + declare covalent link** | classifies the warhead family (F1–F6) and finds the two link atoms automatically, then declares |
| **Propagate covalent ligand to NCS copies…** | takes one built+placed covalent ligand and copies it to the same Cys in every other protein chain of the ASU, by superposing the reference chain onto each target chain (gemmi via `ccp4-python`) and applying that transform; writes a LINK record per copy and loads the augmented model for you to check each in density |

### Refinement: inline refmac5 or the `refmac.sh` wrapper

The covalent refine step runs either the inline `refmac5` call (default) or an
external [`refmac.sh`](https://github.com/pykeko) wrapper. Pass
`use_wrapper=True` (and optionally `add_waters=True`) to
`declare_covalent_link()` / `propagate_covalent_ncs()` to route through the
wrapper, which adds automatic water picking (`findwaters`, via `-W`) after the
covalent refinement — so the link geometry and ordered solvent come out of one
command. The wrapper is located via `$COOTVALENT_REFMAC_SH`, then
`~/bin/refmac.sh`, then `PATH`.

### Console interface (bandicoot: where menus/keys can't be trusted)

Some bandicoot builds ship **without `coot_python`** (and with a stubbed
`coot_toolbar_button` and invisible-stub GTK dialogs), so a menu/toolbar/input
dialog can't be created from Python. They also have **compiled-in native key
accelerators** that intercept keys before Python and are sometimes destructive
(observed: `L` = go-to-ligand, `Ctrl+R` = rock, `Ctrl+D` = delete). So
`cootvalent-keys.py` **does not bind any keys automatically**; the reliable,
collision-free interface is three console functions:

| Call | Action |
|---|---|
| `cv_declare()` | auto-detect the placed warhead (ligand atom 1.2–2.6 Å from a CYS SG) and declare the covalent link |
| `cv_propagate()` | declare + propagate the ligand to the same Cys in every NCS copy |
| `cv_full()` | propagate **and** refine via `refmac.sh` (`-W` waters) |

These auto-detect, so the ligand must already be built/placed at the Cys and
**merged into the protein molecule** (`ligand_from_smiles()` builds it;
`merge_molecules([lig], protein_imol)` merges it). `cv_full()` guesses the MTZ +
ligand dict from the model's directory; override with
`cootvalent_set_refine(mtz="…", lig_dict="…")`.

If you have confirmed a key is free on your build, opt in explicitly:
`cootvalent_bind_keys(propagate="Control_o", full="Control_u")` (it refuses keys
known to be grabbed natively). On classic Coot (with `coot_python`) the
"Cootvalent" menu is added as well.

### MCP bridge — drive a live bcoot from an agent

`cootvalent-mcp-bridge.py` (in-Coot) + `cootvalent_mcp_server.py` (MCP server)
let an MCP client (e.g. Claude Code) drive your **live GUI bcoot** directly,
instead of pasting console lines. It uses a small JSON **file queue** polled on
Coot's GLib main loop (`coot.bandicoot_python_timeout_add`) — non-blocking and
GUI-safe — rather than a socket that would need a pump loop and freeze the GUI.

Setup:
1. The bridge **auto-arms** when Coot sources it at startup — no manual step.
   (Opt out with `COOTVALENT_MCP_NO_AUTOSTART=1`, or arm by hand with
   `cootvalent_mcp_start()`.) Keep a **single** live bcoot: the file queue has no
   cross-process lock, so multiple sessions race on the same requests.
2. Register the server with your MCP client. Example (`mcp.json.example`):
   ```
   claude mcp add cootvalent /opt/anaconda3/bin/python \
       /Users/you/bin/cootvalent_mcp_server.py \
       -e COOTVALENT_MCP_DIR=/Users/you/.cootvalent_mcp
   ```
   (the server needs an interpreter with the `mcp` SDK; the queue dir must match
   the bridge's `$COOTVALENT_MCP_DIR`, default `~/.cootvalent_mcp`).

Tools: `coot_eval`, `cv_build_at_cys`, `cv_warhead_dist`, `cv_merge_ligand`,
`cv_declare`, `cv_propagate`, `cv_full`, `cv_clear_ligands`, `cv_help`,
`cv_status`, `cv_best_cys`, `cv_validate`, `cv_report`, `cv_omit_map`,
`cv_dimple`, `cv_find_ligand`, `load_pdb`, `read_dict`, `close_all`. Note
`coot_eval` runs arbitrary Python in your session — only register this for local,
single-user use.

**Watch what the agent is doing (live).** The bridge echoes each command + its
output to bcoot's stdout (`[mcp] >>> …`) and appends a timestamped transcript to
`~/.cootvalent_mcp/transcript.log`. `tail -f` that file from any terminal to
monitor in real time — it's written inside bcoot, so it works no matter how bcoot
was launched. Env: `COOTVALENT_MCP_ECHO=0` silences the stdout echo;
`COOTVALENT_MCP_TRANSCRIPT` overrides the path (or `""`/`0` to disable).

**`bcoot-console` (macOS/iTerm2 launcher).** `bcoot-console [--with-claude] [DIR]
[bcoot args…]` opens an iTerm2 window. Without `--with-claude`: a live transcript
pane on top and bcoot below (in `DIR`). With `--with-claude`: **claude on top**
(full width, ~65% tall, running `claude --resume`) with **transcript (bottom-left)
+ bcoot (bottom-right)**. The claude pane runs `claude --resume` **in the
invocation directory** — so run it from the project dir whose Claude session you
want to resume (Claude Code history is per-directory). Keep one bcoot + one agent
at a time (the queue has no lock). If **iTerm2 isn't installed**, it falls back to
**Terminal.app** (ships with macOS) opening the same commands in separate windows
(no split panes) — bcoot still launches and the transcript still works.

Optional: make plain `bcoot` open the console. Add to your shell rc a function
that forwards to the launcher (calls the real binary by full path, so no
recursion):
```sh
bcoot() { bcoot-console "$@"; }   # ~/.zshrc etc.; use `command bcoot` for the plain launcher
```

`bandicoot_backend.py` is a separate, older **headless** driver
(`BandicootBackend`) that spawns its own no-graphics Coot over a socket; it is
*not* installed and is kept for anyone wiring headless Coot into an MCP plane.

### `bcoot` CLI — load coords + maps + dicts in one command

`bcoot` (the launcher) is normally just a symlink to `coot`, and stock Coot's
bare-argument handling is unreliable: it mis-reads a `.cif` as mmCIF coordinates
and won't auto-build maps from a `.mtz`. The optional `install-bcoot-cli.sh`
replaces that symlink with a thin wrapper (`./bcoot`) that routes file types
before handing off to the real `coot` wrapper beside it:

```bash
./install-bcoot-cli.sh                       # detects the bandicoot bin, backs up bcoot
bcoot model.pdb data.mtz ligand.cif          # coords + 2Fo-Fc/Fo-Fc maps + ligand dict
```

| Argument | Handling |
|---|---|
| `.pdb` `.ent` `.mmcif` | coordinates — passed straight through to coot |
| `.mtz` | auto **2Fo-Fc + Fo-Fc** map pair (`auto_read_make_and_draw_maps`; auto-detects FWT/PHWT + DELFWT/PHDELWT) |
| `.cif` | ligand **restraint dictionary** (`read_cif_dictionary`) |
| `.map` `.mrc` `.ccp4` | density map (`handle_read_ccp4_map`) |
| trailing `.gz` | unwrapped for type detection |
| `-flags`, PDB ids, other names | passed through to coot unchanged |

Maps/dicts are injected via a generated `--script`, so it doesn't depend on
coot's bare-arg guessing. `BCOOT_CLI_DEBUG=1 bcoot …` prints the rewritten argv
+ generated script and exits without launching. The installer is additive and
reversible (it prints the exact revert command; only `bcoot` changes, `coot` is
untouched).

## Warhead families (Cys-S covalent)

| Family | Chemistry | Detect | Declare / refine | Reacted build |
|---|---|---|---|---|
| F1 | acrylamide → saturated β-thioether | ✅ | ✅ (validated) | ✅ C=C→C–C |
| F2 | α,β-ynamide/butynamide → vinyl thioether | ✅ | ✅ (validated) | ✅ C≡C→C=C |
| F3 | α-halo-acetamide SN2 thioether (incl. **α-chlorofluoroacetamide, CFA**) | ✅ | ✅ (validated, 7XAR) | ✅ dehalogenate (F retained) |
| F4 | epoxide → β-hydroxy thioether | ✅ | ✅ (unvalidated) | ✅ ring-open →OH |
| F5 | maleimide → 3-thiosuccinimide | ✅ | ✅ (unvalidated) | ✅ C=C→saturated |
| F6 | reversible ketone/aldehyde hemithioketal | ✅ | ✅ (unvalidated) | ✅ C=O→C–OH |

**Reacted build**: `cv_build_at_cys(smiles, chain, resno, family=...)` transforms
the unreacted SMILES to the covalent-product form for the family *before* acedrg
(F2 alkyne→vinyl, F1 acrylamide→saturated, F3 α-halo-acetamide→dehalogenated),
so you fit the correct sp²/sp³ geometry with the right bond order — the S is
added later by the link, which deletes the warhead's placeholder H. Pass
`family=None` to build the SMILES verbatim.

## Install

```bash
git clone https://github.com/hilgersmt/cootvalent.git
cd cootvalent
./install.sh          # copies the extensions into ~/.coot-preferences/
./install-bcoot-cli.sh   # optional: bcoot loads .mtz/.cif/.map from the command line
```

Then restart Coot/bcoot. Uninstall by deleting the files from
`~/.coot-preferences/` (install.sh prints the exact command); revert the bcoot
wrapper with the command `install-bcoot-cli.sh` prints.

## Requirements

- **Platform: macOS.** This project is developed, tested, and supported on macOS
  only. The `bcoot` CLI wrapper and the `bcoot-console` launcher use macOS
  `osascript`/`open`; the Python extensions themselves need any Coot with a Python
  console, but the tooling around them is macOS-specific and not maintained for
  Linux/Windows.
- **Coot 0.9.x** with a Python console (bandicoot recommended on macOS Tahoe).
- **CCP4** for `acedrg` (SMILES→dict) and `refmac5` (covalent refinement). The
  extensions source a CCP4 setup script; the default path is
  `/Applications/ccp4-9/bin/ccp4.setup-sh` — edit `CCP4_SETUP` at the top of
  each file if yours differs.
- The auto-detector uses **RDKit via CCP4's `ccp4-python`** (bundled with CCP4-9);
  Coot's own Python does not need RDKit.
- **iTerm2** — *optional but recommended*. `bcoot-console` uses it for the
  split-pane live-monitoring cockpit (transcript + bcoot [+ claude]). Not required:
  without it, `bcoot-console` falls back to **Terminal.app** (built into macOS),
  and everything else works unchanged.

## Validated

On real crystallographic data (2026-07-16):

- **Ligand blind-find** — 1NHZ 0.29 Å, 2P54 0.41 Å RMSD to deposited pose.
- **Covalent declare + refmac** — 5P9J/6JX0 (F1), 8FD9 (F2), 4YHF (edge) all
  refine to canonical S–C within ~0.1 Å.
- **Auto-detect** — F1/F2 correct on 5P9J/6JX0/8FD9; 4YHF (α-cyanoacetamide,
  outside the F1–F6 taxonomy) correctly declines.
- **F3 / CFA (α-chlorofluoroacetamide)** — re-refined **7XAR** (SARS-CoV-2 Mpro,
  ligand BOV at Cys145, 1.6 Å) with the generated F3 link: both NCS copies refine
  to S–C 1.82–1.84 Å with the **α-fluorine retained** (C–F 1.39–1.41 Å),
  R/R-free 0.17/0.19 — matching the deposited covalent geometry. Other confirmed
  CFA-Cys structures: **5Y25** (EGFR Cys797, ligand 8LU, the Nagano/Ojida CFA
  warhead) and **9BSI** (Mpro Cys145, ligand A1AR9).

Full logs in [`overnight/`](overnight/).

## Caveats

- **F4/F5/F6** now have declare + reacted-build support (all sp3 thioether
  links: CYS-EPO / CYS-MAL / CYS-KET), but are **not yet validated** against
  deposited structures the way F1/F2/F3 are — treat their geometry as a starting
  point. **F6 especially**: the hemithioketal is reversible, and the ketone/
  aldehyde reduction can match the wrong carbonyl in a poly-carbonyl ligand, so
  always eyeball the built ligand before declaring.
- **NCS propagation is a geometric starting point, not a verdict.** It places a
  copy at every equivalent Cys assuming the pocket is NCS-conserved; occupancy
  and even presence vary per copy (partial reaction is common), so check each
  propagated ligand against its own density before refining. It uses `gemmi`
  from `ccp4-python` (superposes on Cα within ±15 residues of the Cys, falling
  back to all matched Cα).
- **Pre-form library ligands** (a monomer dict that still carries the *unreacted*
  warhead, e.g. an alkene where the bound form is saturated) can make refmac
  prefer the wrong geometry; `covalent-link.py` renames the ligand to a
  non-library id and supplies the saturated dict to sidestep this.
- Paths (`CCP4_SETUP`, monomer-library roots, the bandicoot install dir) are
  macOS/CCP4-9 defaults — adjust the constants at the top of each file for a
  different layout.

## License

GPL-3.0-or-later — these extensions call Coot's GPL-3 Python API and are a
derivative work of Coot. See [LICENSE](LICENSE).
