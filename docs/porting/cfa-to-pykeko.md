# Port plan — F3/CFA (α-chlorofluoroacetamide) support in PyKeko

**Status:** planned (to implement on the PyKeko dev machine).
**Tracking issue:** [pykeko/Moorhen-PyKeko#1](https://github.com/pykeko/Moorhen-PyKeko/issues/1).
**Direction:** cootvalent → PyKeko (cootvalent has F3/CFA validated; PyKeko handles it only accidentally).
**Repo touched:** `Moorhen-PyKeko` only (no Electron/`PyKeko` changes).
**Effort:** small–medium (mostly data + a ~20-line detector tweak).

## What CFA is

α-chlorofluoroacetamide: `F–CHCl–C(=O)–N<`. Reacts with Cys-S by **SN2** — the
**Cl leaves**, the **α-F is retained** — giving `Cys-S–CHF–C(=O)–N<`. It's a milder,
more selective α-halo-acetamide (Nagano/Ojida warhead). It belongs to family **F3**.

## Current PyKeko behaviour (accidental)

`baby-gru/src/utils/MoorhenCovalentLinkDetector.ts`, F3 branch (~L249–281) routes by
Cl presence only:

```ts
const cbHasCl = cbNeighbors.some((n) => atoms[n.idx].element === "Cl");   // ~L261
const wantedVariant = cbHasCl ? "chloride" : "post";                       // ~L264
```

A chlorofluoroacetamide matches `CYS-CAA-pre`; `CYS-CAA-mod2-chloride.cif` deletes only
`<CL>`, so the F survives — **but** it's mislabelled as plain CAA, has no F-aware
restraints, and `buildAtomMapF3` (`MoorhenCovalentLinkLibrary.ts` ~L539–587) has no
fluorine field. Functionally OK; not explicit, not validated, not tunable.

## Changes

### 1. Registry — `baby-gru/public/MoorhenAssets/cov-links/index.json`
Add two F3 entries. Geometry is identical to CAA (sp³; S–Cβ 1.81 Å; CB-SG-Cβ 100°;
SG-Cβ-CO 110°), so **reuse `CYS-CAA.cif` + `CYS-CAA-mod2-chloride.cif`** (the F needs no
mod op — it is neither tokenized nor deleted):

```jsonc
{
  "id": "CYS-CAA-pre-cfa",
  "family": "F3",
  "name": "Cys-S to alpha-chlorofluoroacetamide (Cl leaves, alpha-F retained)",
  "drugs": ["Nagano/Ojida CFA probes (free drug)"],
  "smarts": "[F][C:1]([Cl])C(=O)N",
  "mapping": { "cb": 1 },
  "link_cif": "CYS-CAA.cif",
  "mod2_variant": "chloride",
  "mod2_cif": "CYS-CAA-mod2-chloride.cif",
  "$comment": "CFA. Validated in cootvalent on 7XAR (Mpro C145), 5Y25 (EGFR C797), 9BSI."
},
{
  "id": "CYS-CAA-post-cfa",
  "family": "F3",
  "name": "Cys-S to alpha-fluoro-beta-thioether (CFA post-product)",
  "drugs": ["CFA probes (bound)"],
  "smarts": "[F][C:1]([#16])C(=O)N",
  "mapping": { "cb": 1 },
  "link_cif": "CYS-CAA.cif",
  "mod2_variant": "post"
}
```

> Alternative if CFA is ever given distinct geometry/restraints: split out `CYS-CFA.cif`
> + `CYS-CFA-mod2-chlorofluoride.cif` cloned from the CAA pair (mod2 deletes only `<CL>`,
> keeps the C–F bond). Not needed for parity — the geometry matches CAA.

### 2. Detector — `MoorhenCovalentLinkDetector.ts` (F3 branch)
Make it F-aware so CFA is recognised and labelled distinctly rather than absorbed into
plain CAA:

```ts
const cbHasCl = cbNeighbors.some((n) => atoms[n.idx].element === "Cl");
const cbHasF  = cbNeighbors.some((n) => atoms[n.idx].element === "F");
// entry id: pre with Cl (CFA if an F is also on Cbeta), else post
const entryId = cbHasCl
  ? (cbHasF ? "CYS-CAA-pre-cfa" : "CYS-CAA-pre")
  : (cbHasF ? "CYS-CAA-post-cfa" : "CYS-CAA-post");
```
(Keep `mod2_variant` = `chloride` for the pre form; the registry `link_cif`/`mod2_cif`
lookup then resolves to the CAA templates.)

### 3. Atom map — `MoorhenCovalentLinkLibrary.ts` `buildAtomMapF3` (~L539)
Add an optional `f` field recording the retained α-fluorine (parallel to the existing
`cl`/`hcb` fields) for completeness and any future F-restraint work. It does not need a
placeholder token in the current CAA mod2.

### 4. Validation notes
Add the real CFA-Cys structures to the F3 notes / a test: **7XAR** (SARS-CoV-2 Mpro
Cys145, ligand BOV), **5Y25** (EGFR Cys797, 8LU), **9BSI** (Mpro Cys145, A1AR9) —
cootvalent re-refined 7XAR to S–Cβ 1.82–1.84 Å with C–F 1.39–1.41 Å retained.

## Acceptance criteria

- A ligand with a chlorofluoroacetamide warhead auto-detects as the **CFA** entry
  (labelled), not plain CAA.
- Declaring the link deletes Cl, keeps the α-F, and refmac converges to S–Cβ ~1.81 Å
  with the C–F intact.
- Plain chloroacetamide (no α-F) still resolves to `CYS-CAA-pre`/`-post` unchanged.

## Reference (cootvalent)

- Reaction SMARTS: `cootvalent-keys.py` `_REACT_RXN["F3"]` =
  `[Cl,Br,I][C:1][C:3](=[O:4])[N:5]>>[C:1][C:3](=[O:4])[N:5]` (only Cl/Br/I leave; F stays).
- Registry entry: `cov-links/families.json` F3 `variants.cfa`.
- Detector geometry/typing: `covalent-detect.py` (F3 = Cβ directly on the amide carbonyl).
