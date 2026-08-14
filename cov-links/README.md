# cov-links — shared covalent-warhead chemistry registry

**Single source of truth for the Cys-S covalent warhead families (F1–F6), shared by
both implementations:**

- **cootvalent** — native Coot / bandicoot, Python + CCP4 (`acedrg`/`refmac5`/`gemmi`)
- **PyKeko** — Moorhen / Electron, TypeScript + RDKit-WASM

The two apps are different stacks, so they can't share *code* — but the covalent
**chemistry is data**: family taxonomy, link-dict ids, geometry targets (S–Cβ
distance + angles), reacted-SMARTS, and the mod1/mod2 dictionary transforms. That
data was previously authored twice (PyKeko as `cov-links/*.cif` + `index.json`;
cootvalent hardcoded in `covalent-link.py` `FAMILIES` + `cootvalent-keys.py`
`_REACT_RXN`) and **drifted** — e.g. F3/F4/F5/F6 sp³ angles, the F6 S–C distance
(1.83 vs 1.85), and the F4/F6 link ids (`CYS-EPX`↔`CYS-EPO`, `CYS-RVC`↔`CYS-KET`).

This package ends that: **both consumers load `families.json` instead of hardcoding.**

## Files

| File | Role |
|---|---|
| `families.json` | machine-readable registry: 6 families, geometry, reacted-SMARTS, mod1/mod2 semantics, validation manifest |
| `covlinks_loader.py` | Python loader (cootvalent side) — turns `families.json` into the `FAMILIES`/geometry/`_REACT_RXN` structures cootvalent otherwise hardcodes |
| `CYS-*.cif`, `*-mod2-*.cif` | *(to be moved here from PyKeko's `cov-links/`)* the CCP4 monomer-library link + mod2 templates |

## Canonical choices (reconciliation)

Where the two implementations disagreed, the registry adopts:

- **Geometry** → PyKeko's per-family, AceDRG-cross-validated values (cootvalent
  used a generic sp³ 100°/113° for F3–F6; PyKeko's 110°/110°/112°/109° and F6
  1.83 Å are validated). cootvalent picks these up automatically via the loader.
- **Link ids** → PyKeko's incumbent CIF filenames: **`CYS-EPX`** (F4, was cootvalent
  `CYS-EPO`), **`CYS-RVC`** (F6, was cootvalent `CYS-KET`). `link_id_prev_cootvalent`
  is recorded per entry for the migration.
- **Reacted-SMARTS** → cootvalent's `_REACT_RXN` (PyKeko doesn't regenerate the graph;
  it patches the dict via mod2 — but the SMARTS are the portable statement of the
  reaction and belong here).
- **F3/CFA** → cootvalent's α-chlorofluoroacetamide handling (Cl leaves, **F retained**)
  + its real-structure validation (7XAR/5Y25/9BSI). PyKeko's F3 was AceDRG-only; this
  is a cootvalent → PyKeko propagation.

## Consumer contract

1. **Load, don't hardcode.** Read geometry/ids/SMARTS/mod2 from `families.json`.
2. **CIF ↔ JSON consistency.** The `data_link_<id>` and `*-mod2-*.cif` templates must
   agree with `families.json`; a CI check (TODO) should diff the numbers.
3. **Additive schema.** Bump `schema` on breaking changes; add fields, don't repurpose.

## Migration path

**Phase 1 (this branch):** scaffold — `families.json` + `loader.py` + docs. Nothing
in the live cootvalent code changes yet.

**Phase 2 (done):** cootvalent consumes the loader — each consumer resolves the
cov-links dir (`$COOTVALENT_COVLINKS` → `~/.coot-preferences/cov-links` → beside
the script) and falls back to its own literals if not found:
- `covalent-link.py` `FAMILIES` link-id/target/esd/kind ← `covlinks_loader.families()`
- `covalent-link.py` `_build_link_cif` angles ← `covlinks_loader.link_angles()`
  (this is where the validated per-family angles land — the "PyKeko-ahead geometry")
- `cootvalent-keys.py` `_REACT_RXN` ← `covlinks_loader.reaction_smarts()`
- `cootvalent-keys.py` `DECLARABLE` ← `covlinks_loader.declarable()` (un-gates F4/F5/F6)

**Phase 3:** move PyKeko's `CYS-*.cif` + `*-mod2-*.cif` into this package; point
PyKeko's registry loader at `families.json` (or add a build-time consistency check);
add the CI diff.

**Phase 4 (recommended):** promote `cov-links/` to a **standalone `pykeko/cov-links`
repo**, vendored by both cootvalent and PyKeko as a git submodule/subtree, so a new
family or geometry fix is one data edit that reaches both.
