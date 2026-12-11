# Shared bodies: one algorithm for v1 and v2

This document records how the `rdkit-v2` branch ports v1's algorithms to `RDMol`: the design, code before and after a port, how v1 and v2 call in, what it costs, and what would change it. [README-v2.md](README-v2.md) summarizes the branch, and `CLAUDE.md` lists the rules each port follows.

## The decision

Each algorithm that both molecule types run has **one body**: a function template over the molecule type, in a header under a `Shared/` directory. The template reads and edits atoms and bonds through handles, `AtomHandle<Mol>` and `BondHandle<Mol>` (`Shared/MolHandles.h`), and the molecule as a whole through `MolAccessor<Mol>`, a struct of static members. Each molecule type specializes all three. v1's source file builds the template for `ROMol` and keeps v1's entry point. A file under a `V2/` directory builds it for `RDMol` and defines v2's entry point.

```mermaid
flowchart LR
  v1user["v1 caller<br/>MolOps::f(ROMol)"] --> v1entry["v1 entry point<br/>Code/GraphMol/F.cpp"]
  v2user["v2 caller<br/>v2::MolOps::f(RDMol)"] --> v2entry["v2 entry point<br/>Code/GraphMol/V2/F.cpp"]
  v1entry --> body["Shared::F::f, a template over Mol<br/>Code/GraphMol/Shared/F.h"]
  v2entry --> body
  body -->|"Mol = ROMol"| v1acc["MolAccessor and handles for ROMol<br/>MolAccess.h"]
  body -->|"Mol = RDMol"| v2acc["MolAccessor and handles for RDMol<br/>V2/MolAccess.h"]
```

Every algorithm ported so far uses it:
- Ring finding, sanitization, Kekulization, aromaticity, and adding and removing hydrogens.
- Stereo cleanup, conjugation and hybridization, and the distance matrix.
- Subgraph enumeration, the fingerprint generators, and CIP labeling.

## Why one body

- **A v2 copy of each algorithm** never conflicts with upstream changes to v1's file, but misses them without notice. A shared body turns each upstream change into a merge conflict on `master`, which is the point at which someone has to look.
- **A standalone v2 codebase** would duplicate most of v1's core unchanged, and every later port would drift from v1's fixes.
- **NVIDIA's design, `ROMol` as a view over `RDMol` storage,** conflicts across the core files when merged into `master`, and ties `RDMol` to `ROMol`'s semantics.
- **Converting an `RDMol` to `ROMol`, running v1, and converting back** copies the molecule twice per call, and gives v2 none of `RDMol`'s speed or its thread-safety rule.

## Anatomy of a port

| Piece | Where | What it holds |
|---|---|---|
| Body | `Code/GraphMol/Shared/F.h`, or a `Shared/` directory beside the v1 code (`Fingerprints/Shared/`, `Subgraphs/Shared/`) | `template <class Mol> ... f(Mol &mol, ...)` in `RDKit::Shared::F`, inside an unnamed namespace |
| Accessor, primary template | `Code/GraphMol/Shared/MolAccessor.h` | `template <class Mol> struct MolAccessor;` and the conventions below |
| Handles, primary templates | `Code/GraphMol/Shared/MolHandles.h` | `AtomHandle<Mol>` and `BondHandle<Mol>`, the concepts that list their members, and `atomsOf`, `bondsOf`, `atomAt`, `bondAt`, and `bondBetween`, which make them |
| Accessor and handles for v1 | `Code/GraphMol/MolAccess.h` | `MolAccessor<ROMol>`, `MolAccessor<RWMol>` deriving from it, and the handles of an `ROMol` or `RWMol` |
| Accessor and handles for v2 | `Code/GraphMol/V2/MolAccess.h` | `MolAccessor<v2::RDMol>` and the handles of an `RDMol` |
| v1 entry point | v1's own file, such as `Code/GraphMol/FindRings.cpp` | v1's signature, calling `Shared::F::f(mol, ...)` |
| v2 entry point | the file of the same name under `V2/`, declared in `V2/MolOps.h` or another `V2/` header | v2's signature, calling the same body |
| Tests | `V2/catch_rdmol_ops.cpp`, `Fingerprints/V2/catch_fingerprints.cpp`, `Subgraphs/V2/catch_subgraphs.cpp`, `SmilesParse/V2/catch_smiles_write.cpp` | each function run on both types for the same molecules, with the results compared |

Conventions the bodies rely on:
- **Descriptors, not indices.** An atom is an `Atom*` for `ROMol` and an `atomindex_t` for `RDMol`; a bond is a `Bond*` or a `std::uint32_t`. A handle holds the molecule and a descriptor, which `descriptor()` returns and `index()` turns into an index. `ROMol` finds a bond by index in linear time, so a body walks `atom.bonds()`, `atomsOf(mol)`, and `bondsOf(mol)` rather than indices.
- **v1's enumerations.** `Atom::HybridizationType`, `Bond::BondType`, `Bond::BondStereo`, and the rest are v1's in both instantiations.
- **Handles for atoms and bonds.** A body calls `atom.atomicNum()` and `bond.setBondType(BondType::DOUBLE)`. Each molecule type defines its handles as partial specializations constrained on the type, whose members read its storage directly: v1's call `Atom` and `Bond` methods, and v2's read `RDMol`'s arrays. The concepts in `Shared/MolHandles.h` list the members once, and a `static_assert` beside each specialization checks it against them, so a member that one type lacks fails in that type's header rather than in a body. A mutator requires a molecule that is not `const`. A container that outlives a loop holds descriptors, since a v2 handle is four times the size of its index. [Example 4](#example-4-handles) compares handles with static accessor members.
- **Static members for the molecule as a whole.** `MolAccessor<Mol>` holds what belongs to no single atom or bond, such as `A::numAtoms(mol)`, `A::ringInfo(mol)`, stereo groups, the molecule's properties, and the entry-point members below. Overloads on `const Mol &` and `Mol &` keep a body that holds a `const` molecule from calling a mutator.
- **An unnamed namespace.** Internal linkage, as for a function local to the including file, lets the compiler inline the body into each entry point.
- **v1 names nothing from v2.** v1's files include the bodies, so nothing under `Shared/` includes a `V2/` header or names `RDMol`, `AtomEnums`, `BondEnums`, `PropToken`, or `v2::detail`. The `rdmol` CI job checks every v1 file for these.

## How v1 and v2 call in

C++ callers reach a body only through an entry point:

```text
v1:  MolOps::symmetrizeSSSR(ROMol&, ...)            Code/GraphMol/FindRings.cpp
       -> Shared::FindRings::symmetrizeSSSR<ROMol>   Code/GraphMol/Shared/FindRings.h
            -> MolAccessor<ROMol>::ringInfo, ...     Code/GraphMol/MolAccess.h

v2:  v2::MolOps::symmetrizeSSSR(RDMol&, ...)        Code/GraphMol/V2/FindRings.cpp
       -> Shared::FindRings::symmetrizeSSSR<RDMol>   Code/GraphMol/Shared/FindRings.h
            -> MolAccessor<RDMol>::ringInfo, ...     Code/GraphMol/V2/MolAccess.h
```

Python goes through each version's wrapper to the same entry points:

```text
v1:  Chem.GetSymmSSSR(mol)       Code/GraphMol/Wrap/MolOps.cpp (Boost)
                                 or Code/GraphMol/nbWrap/MolOps.cpp (nanobind)
       -> MolOps::symmetrizeSSSR(ROMol&, ...)

v2:  v2.GetSymmSSSR(mol)         Code/GraphMol/nbWrap/v2/rdmolops.cpp
       -> writeMol(holder, ...)  releases the GIL and takes the molecule's exclusive lock
            -> v2::MolOps::symmetrizeSSSR(RDMol&, ...)
```

A body that runs another algorithm calls it through an **entry-point member** of `MolAccessor`, not through the other template. The call then reaches whichever entry point the molecule type has, with any checks that entry point makes. Sanitization's body finds the symmetrized SSSR this way:

```cpp
// Code/GraphMol/Shared/Sanitize.h, inside template <class Mol> sanitizeMol
A::symmetrizeSSSR(mol, arings, MolOps::SymmetrizeSSSRAlgorithm::DEFAULT,
                  recalcSSSR);

// Code/GraphMol/MolAccess.h
static int symmetrizeSSSR(ROMol &mol, VECT_INT_VECT &res,
                          MolOps::SymmetrizeSSSRAlgorithm algorithm,
                          bool recalcSSSR) {
  return MolOps::symmetrizeSSSR(mol, res, algorithm, recalcSSSR);
}

// Code/GraphMol/V2/MolAccess.h
static int symmetrizeSSSR(v2::RDMol &mol, VECT_INT_VECT &res,
                          MolOps::SymmetrizeSSSRAlgorithm algorithm,
                          bool recalcSSSR) {
  return v2::MolOps::symmetrizeSSSR(mol, res, algorithm, recalcSSSR);
}
```

## Example 1: a small body

`numPiElectrons` before the port, in v1's `Code/GraphMol/Atom.cpp`:

```cpp
unsigned int numPiElectrons(const Atom &atom) {
  unsigned int res = 0;
  if (atom.getIsAromatic()) {
    res = 1;
  } else if (atom.getHybridization() != Atom::SP3) {
    auto val =
        static_cast<unsigned int>(atom.getValence(Atom::ValenceType::EXPLICIT));
    unsigned int physical_bonds = atom.getNumExplicitHs();
    const auto &mol = atom.getOwningMol();
    for (const auto bond : mol.atomBonds(&atom)) {
      if (bond->getValenceContrib(&atom) != 0.0) {
        ++physical_bonds;
      }
    }
    CHECK_INVARIANT(val >= physical_bonds,
                    "explicit valence exceeds atom degree");
    res = val - physical_bonds;
  }
  return res;
}
```

After the port, the body in `Code/GraphMol/Shared/Atom.h` keeps v1's structure line for line, with a handle's member where v1 called a method:

```cpp
namespace RDKit::Shared::Atoms {
namespace {
template <class Mol, class AtomRef>
unsigned int numPiElectrons(const Mol &mol, AtomRef descriptor) {
  const AtomHandle<const Mol> atom(mol, descriptor);
  unsigned int res = 0;
  if (atom.isAromatic()) {
    res = 1;
  } else if (atom.hybridization() != Atom::SP3) {
    auto val = static_cast<unsigned int>(atom.explicitValence());
    unsigned int physical_bonds = atom.numExplicitHs();
    for (const auto bond : atom.bonds()) {
      if (bond.valenceContrib(atom) != 0.0) {
        ++physical_bonds;
      }
    }
    CHECK_INVARIANT(val >= physical_bonds,
                    "explicit valence exceeds atom degree");
    res = val - physical_bonds;
  }
  return res;
}
}  // namespace
}  // namespace RDKit::Shared::Atoms
```

v1's entry point keeps its signature, and keeps v1-only behavior in front of the body. Here v1 answers for an atom with no owning molecule, which `RDMol` has no equivalent of:

```cpp
// Code/GraphMol/Atom.cpp
#include "MolAccess.h"
#include "Shared/Atom.h"

unsigned int numPiElectrons(const Atom &atom) {
  // An aromatic or sp3 atom's count needs no molecule, so an atom without an
  // owner gets one too.
  if (!atom.hasOwningMol()) {
    if (atom.getIsAromatic()) {
      return 1;
    }
    if (atom.getHybridization() == Atom::SP3) {
      return 0;
    }
  }
  return Shared::Atoms::numPiElectrons(atom.getOwningMol(), &atom);
}
```

v2's entry point is one line:

```cpp
// Code/GraphMol/V2/Atom.cpp
#include <GraphMol/V2/MolAccess.h>
#include <GraphMol/V2/RDMol.h>
#include <GraphMol/Shared/Atom.h>

namespace RDKit::v2 {
unsigned int numPiElectrons(const RDMol &mol, atomindex_t atomIndex) {
  return RDKit::Shared::Atoms::numPiElectrons(mol, atomIndex);
}
}  // namespace RDKit::v2
```

Each type's atom handle maps the members onto its own storage:

```cpp
// Code/GraphMol/MolAccess.h, in AtomHandle for ROMol and RWMol
bool isAromatic() const { return atom()->getIsAromatic(); }
unsigned int explicitValence() const {
  return atom()->getValence(Atom::ValenceType::EXPLICIT);
}

// Code/GraphMol/V2/MolAccess.h, in AtomHandle for RDMol
bool isAromatic() const { return atomData().getIsAromatic(); }
unsigned int explicitValence() const {
  return v2::MolOps::details::explicitValenceWithFixedHs(constMol(),
                                                         descriptor());
}
```

`explicitValence` is where the two types differ. v1's explicit valence includes an atom's explicit-hydrogen count, which `RDMol` replaces with a fixed implicit count (README-v2.md's "Hydrogens"). v2's handle adds that fixed count, so the body sees the valence v1 would, and stays the same for both types.

## Example 2: legacy modes

`symmetrizeSSSR` before the port, in v1's `Code/GraphMol/FindRings.cpp`:

```cpp
int symmetrizeSSSR(ROMol &mol, VECT_INT_VECT &res,
                   SymmetrizeSSSRAlgorithm algorithm, bool recalcSSSR,
                   bool includeDativeBonds, bool includeHydrogenBonds) {
  auto ringInfo = mol.getRingInfo();
  if (ringInfo->isInitialized()) {
    ringInfo->reset(recalcSSSR);
  }
  ringInfo->initialize(FIND_RING_TYPE_SYMM_SSSR);

  if (algorithm == SymmetrizeSSSRAlgorithm::DEFAULT) {
    algorithm = getUseLegacyRingFinding() ? SymmetrizeSSSRAlgorithm::LEGACY
                                          : SymmetrizeSSSRAlgorithm::RDL;
  }

  if (algorithm != SymmetrizeSSSRAlgorithm::LEGACY) {
    if (!ringInfo->areRingFamiliesInitialized()) {
      ringInfo->preallocate(mol.getNumAtoms(), mol.getNumBonds());
      findRingFamilies(mol, includeDativeBonds, includeHydrogenBonds);
    }
    res = ringInfo->atomRelevantCycles();
    FindRings::storeRingsInfo(mol, res);
  } else {
    legacySymmetrizeSSSR(mol, res, includeDativeBonds, includeHydrogenBonds);
  }
  return rdcast<int>(res.size());
}
```

v2 has no legacy modes (README-v2.md's overview). Where v1 keeps a legacy path behind a global switch, v2 ports only the path v1 runs with the switch off. `MolAccessor<Mol>::hasLegacyModes` is `true` for `ROMol` and `RWMol` and `false` for `RDMol`, and the body tests it with `if constexpr`, so v2 builds no legacy code:

```cpp
// Code/GraphMol/Shared/FindRings.h
template <class Mol>
int symmetrizeSSSR(Mol &mol, VECT_INT_VECT &res,
                   MolOps::SymmetrizeSSSRAlgorithm algorithm, bool recalcSSSR,
                   bool includeDativeBonds, bool includeHydrogenBonds) {
  using A = MolAccessor<std::remove_const_t<Mol>>;
  using MolOps::SymmetrizeSSSRAlgorithm;
  if constexpr (!A::hasLegacyModes) {
    if (algorithm == SymmetrizeSSSRAlgorithm::LEGACY) {
      throw ValueErrorException(
          "v2 has no legacy ring finding: use the RDL or DEFAULT algorithm");
    }
  }
  auto ringInfo = A::ringInfo(mol);
  if (ringInfo->isInitialized()) {
    ringInfo->reset(recalcSSSR);
  }
  ringInfo->initialize(FIND_RING_TYPE_SYMM_SSSR);

  if constexpr (A::hasLegacyModes) {
    if (algorithm == SymmetrizeSSSRAlgorithm::DEFAULT) {
      algorithm = MolOps::getUseLegacyRingFinding()
                      ? SymmetrizeSSSRAlgorithm::LEGACY
                      : SymmetrizeSSSRAlgorithm::RDL;
    }
    if (algorithm == SymmetrizeSSSRAlgorithm::LEGACY) {
      legacySymmetrizeSSSR(mol, res, includeDativeBonds, includeHydrogenBonds);
      return rdcast<int>(res.size());
    }
  }

  if (!ringInfo->areRingFamiliesInitialized()) {
    ringInfo->preallocate(A::numAtoms(mol), A::numBonds(mol));
    findRingFamilies(mol, includeDativeBonds, includeHydrogenBonds);
  }
  res = ringInfo->atomRelevantCycles();
  storeRingsInfo(mol, res);
  return rdcast<int>(res.size());
}
```

Both entry points pass through:

```cpp
// Code/GraphMol/FindRings.cpp
int symmetrizeSSSR(ROMol &mol, VECT_INT_VECT &res,
                   SymmetrizeSSSRAlgorithm algorithm, bool recalcSSSR,
                   bool includeDativeBonds, bool includeHydrogenBonds) {
  return Shared::FindRings::symmetrizeSSSR(mol, res, algorithm, recalcSSSR,
                                           includeDativeBonds,
                                           includeHydrogenBonds);
}

// Code/GraphMol/V2/FindRings.cpp
int symmetrizeSSSR(RDMol &mol, VECT_INT_VECT &res,
                   SymmetrizeSSSRAlgorithm algorithm, bool recalcSSSR,
                   bool includeDativeBonds, bool includeHydrogenBonds) {
  return RDKit::Shared::FindRings::symmetrizeSSSR(
      mol, res, algorithm, recalcSSSR, includeDativeBonds,
      includeHydrogenBonds);
}
```

The body's v1 instantiation compiles to the same code as v1's function before the port. Ports check this by comparing the object code of each v1 function before and after.

## Example 3: behavior that differs by type

Some behavior can't be shared, because v1 does something that v2's rules forbid or that v2 has not ported. A class template that each type's file specializes carries the difference. Morgan's chirality options read CIP labels. v1 assigns missing labels by writing to its `const` input; v2 forbids that (README-v2.md's "Threads"), so it raises instead, and the caller labels the molecule with v2's `CIPLabeler`:

```cpp
// Code/GraphMol/Fingerprints/Shared/MorganGenerator.h
template <class Mol>
class MorganChirality;  // ensureLabels, atomCode, bondCode

// ...inside template <class Mol> getEnvironments
if (morganArguments->df_includeChirality && useCIPLabeler<Mol>()) {
  MorganChirality<Mol>::ensureLabels(mol);
}

// Code/GraphMol/Fingerprints/MorganGenerator.cpp (v1)
template <>
class MorganChirality<ROMol> {
 public:
  static void ensureLabels(const ROMol &mol) {
    if (!mol.hasProp(common_properties::_CIPComputed)) {
      CIPLabeler::assignCIPLabels(const_cast<ROMol &>(mol));
    }
  }
  // atomCode and bondCode read each atom's and bond's _CIPCode.
};

// Code/GraphMol/Fingerprints/V2/MorganGenerator.cpp (v2)
template <>
class MorganChirality<v2::RDMol> {
 public:
  static void ensureLabels(const v2::RDMol &mol) {
    v2::detail::requireCIPLabels(mol);  // raises without _CIPComputed
  }
  // atomCode and bondCode read _CIPCode through a PropToken.
};
```

The ways a port handles a difference, from lightest to heaviest:
1. **A handle or accessor member** that each type implements its own way, such as the atom handle's `explicitValence`.
2. **A trait** tested with `if constexpr`, such as `hasLegacyModes`.
3. **Work in the entry point** before or after the body, such as v1's `numPiElectrons` answer for an atom without an owner.
4. **A per-type class template** that the body calls, such as `MorganChirality`, or `MolStackOps`, which builds and reads the canonical traversal's stack elements: v1's hold an `Atom *` or `Bond *`.
5. **Separate code under `V2/`** that calls shared pieces. v2's `FingerprintGenerator` has its own class hierarchy over `RDMol`, and calls the shared `FingerprintAssembly` functions, generator bodies, and JSON layout (`FingerprintJSON`).

## Example 4: handles

A body could read atoms and bonds through static accessor members that take the molecule and a descriptor, `A::atomicNum(mol, atom)`, rather than through handles. Each excerpt below, from `Shared/Kekulize.h`, shows v1's code before the port, then the same lines in each form.

### Counting an atom's bond orders (`markDbondCands`)

v1, in `Code/GraphMol/Kekulize.cpp` before the port:

```cpp
for (const auto bond : mol.atomBonds(at)) {
  auto otherAt = bond->getOtherAtom(at);
  if (otherAt->getAtomicNum() && !otherAt->getIsAromatic() &&
      inAllAtms.test(otherAt->getIdx())) {
    ++nonArNonDummyNbr;
  }
  if (bond->getIsAromatic() && (bond->getBondType() == Bond::SINGLE ||
                                bond->getBondType() == Bond::DOUBLE ||
                                bond->getBondType() == Bond::AROMATIC)) {
    ++sbo;
    makeSingle.push_back(bond);
  } else {
    int bondContrib = std::lround(bond->getValenceContrib(at));
```

<table>
<tr><th>Accessor members</th><th>Handles</th></tr>
<tr>
<td>

```cpp
for (const auto bond : A::atomBonds(mol, at)) {
  auto otherAt = A::otherAtom(mol, bond, at);
  if (A::atomicNum(mol, otherAt) &&
      !A::atomIsAromatic(mol, otherAt) &&
      inAllAtms.test(A::atomIndex(mol, otherAt))) {
    ++nonArNonDummyNbr;
  }
  const auto type = A::bondType(mol, bond);
  if (A::bondIsAromatic(mol, bond) &&
      (type == BondType::SINGLE ||
       type == BondType::DOUBLE ||
       type == BondType::AROMATIC)) {
    ++sbo;
    makeSingle.push_back(bond);
  } else {
    int bondContrib =
        std::lround(A::valenceContrib(mol, bond, at));
```

</td>
<td>

```cpp
for (const auto bond : at.bonds()) {
  auto otherAt = bond.otherAtom(at);
  if (otherAt.atomicNum() &&
      !otherAt.isAromatic() &&
      inAllAtms.test(otherAt.index())) {
    ++nonArNonDummyNbr;
  }
  const auto type = bond.bondType();
  if (bond.isAromatic() &&
      (type == BondType::SINGLE ||
       type == BondType::DOUBLE ||
       type == BondType::AROMATIC)) {
    ++sbo;
    makeSingle.push_back(bond.descriptor());
  } else {
    int bondContrib =
        std::lround(bond.valenceContrib(at));
```

</td>
</tr>
</table>

`makeSingle` outlives the loop, so it holds descriptors: `Bond*` for v1, as before the port, and a bond index for v2.

### Placing a double bond (`kekulizeWorker`)

v1, before the port:

```cpp
auto bnd = mol.getBondBetweenAtoms(curr, ncnd);
bnd->setBondType(Bond::DOUBLE);
if (bnd->getBondDir() != Bond::BondDir::NONE) {
  bnd->setBondDir(Bond::BondDir::NONE);
}
dBndAdds[bnd->getIdx()] = 1;
```

<table>
<tr><th>Accessor members</th><th>Handles</th></tr>
<tr>
<td>

```cpp
auto bnd = A::bondBetween(mol, curr, ncnd);
A::setBondType(mol, bnd, BondType::DOUBLE);
if (A::bondDir(mol, bnd) != BondDir::NONE) {
  A::setBondDir(mol, bnd, BondDir::NONE);
}
dBndAdds[A::bondIndex(mol, bnd)] = 1;
```

</td>
<td>

```cpp
auto bnd = bondBetween(mol, curr, ncnd);
bnd.setBondType(BondType::DOUBLE);
if (bnd.bondDir() != BondDir::NONE) {
  bnd.setBondDir(BondDir::NONE);
}
dBndAdds[bnd.index()] = 1;
```

</td>
</tr>
</table>

### Restoring aromaticity (`KekulizeIfPossible`)

v1, before the port:

```cpp
for (unsigned int i = 0; i < mol.getNumBonds(); ++i) {
  if (aromaticBonds[i]) {
    auto bond = mol.getBondWithIdx(i);
    bond->setIsAromatic(true);
    bond->setBondType(Bond::BondType::AROMATIC);
  }
}
for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
  if (aromaticAtoms[i]) {
    mol.getAtomWithIdx(i)->setIsAromatic(true);
  }
}
```

<table>
<tr><th>Accessor members</th><th>Handles</th></tr>
<tr>
<td>

```cpp
for (unsigned int i = 0; i < A::numBonds(mol); ++i) {
  if (aromaticBonds[i]) {
    auto bond = A::bondWithIndex(mol, i);
    A::setBondIsAromatic(mol, bond, true);
    A::setBondType(mol, bond, BondType::AROMATIC);
  }
}
for (unsigned int i = 0; i < A::numAtoms(mol); ++i) {
  if (aromaticAtoms[i]) {
    A::setAtomIsAromatic(
        mol, A::atomWithIndex(mol, i), true);
  }
}
```

</td>
<td>

```cpp
for (unsigned int i = 0; i < A::numBonds(mol); ++i) {
  if (aromaticBonds[i]) {
    auto bond = bondAt(mol, i);
    bond.setIsAromatic(true);
    bond.setBondType(BondType::AROMATIC);
  }
}
for (unsigned int i = 0; i < A::numAtoms(mol); ++i) {
  if (aromaticAtoms[i]) {
    atomAt(mol, i).setIsAromatic(true);
  }
}
```

</td>
</tr>
</table>

The loop bounds stay on the accessor, as members of the molecule as a whole.

### What the handles change

- **Calls.** Across the 50 headers under `Shared/` directories, the bodies made 1486 accessor calls for single atoms and bonds and 671 for the molecule as a whole. With handles they make none of the first and 412 of the second, in 26 headers, and `MolAccessor` keeps only the molecule's members. `Shared/Kekulize.h` makes 29 where it made 129 (counted 2026-12-10).
- **Indices and missing bonds.** `bond.index()` replaces `A::bondIndex(mol, bond)`, and a `BondHandle` tests false where `A::hasBond` would.
- **`const`.** A mutator called through a handle of a `const` molecule fails at the call, naming the member and its unmet constraint.
- **v1's writable pointers.** v1's graph gives writable `Atom *` and `Bond *` even from a `const` molecule, and some v1 callers fill containers of them, such as the pairs `Atropisomers::getAtropisomerAtomsAndBonds` returns. `bondDescriptors()`, `neighborDescriptors()`, `beginAtomDescriptor()`, and `endAtomDescriptor()` return descriptors as each type's graph gives them, so those bodies need no `const_cast`.
- **Object code.** Built at `-O3` and compared function by function with the accessor version, 4,316 of v1's 4,546 functions in the 25 files that build a body for v1 compile to the same instructions. 179 more differ only in block order or alignment, 15 are instantiations renamed for a `const` descriptor, a handle member, or `emplace_back`'s overload for a temporary, with the same bodies, and 2 are new `emplace_back` instantiations. 34 differ in their instructions, 14 of them only in branches, register moves, or stack slots. The largest are `canonicalizeFragment`, where two blocks behind handle reads are duplicated, and the atropisomer detection functions, which gain six instructions on their exception-cleanup paths from the lifetimes of local handles. v1's instruction count rises by 96 of 530,247, and v2's by 456 of 350,390, mostly where loops over `atomsOf` and `bondsOf` change counter arithmetic and register allocation (measured 2026-12-10, conda-forge clang, arm64).

## Rules, and what checks them

| Rule | Check |
|---|---|
| v1 names nothing from v2 | The `rdmol` CI job's "Check that v1 names nothing from v2" step |
| No writes behind `const` in v2 or `Shared/` | The `rdmol` CI job's "Check for writes behind const" step; the `rdmol-tsan` job runs the test cases that start threads, which carry the `[threads]` tag, under ThreadSanitizer |
| v1's behavior is unchanged | v1's own tests of each shared algorithm, which the `rdmol` job runs; the v1-versus-v2 comparisons |
| v1's speed is unchanged | The object code of each v1 function, compared before and after a port; `Code/Bench/molops.cpp`, `Code/Bench/fingerprint.cpp`, and `Code/Bench/stereo.cpp` |
| v2 has no legacy modes | `hasLegacyModes`; comparisons against v1 with each legacy switch off |
| Where v2 lacks a port, it raises rather than guessing | Tests that v2 raises wherever v1 would run the missing code |

## Costs

- **Upstream merges conflict by design.** With v1's body moved into `Shared/`, an upstream fix to v1's file conflicts on the next `master` merge, and resolving it means applying the fix to the shared body. That is the intended trade for never missing a fix, but each merge costs review time.
- **The handles and MolAccessor grow with each port.** Each type's atom and bond handles have about 140 members between them, and its `MolAccessor` about 70 more for the molecule as a whole (counted 2026-12-10). A member added for one body must be added for each type. The concepts catch a handle member that one type lacks in that type's header; a missing `MolAccessor` member still shows up as a template error far from its cause.
- **Each file that calls a body compiles its own copy.** Internal linkage trades code size for inlining.
- **Templates are harder to read and debug** than plain functions. Errors from a body name handle and `MolAccessor<Mol>` members, not `Atom` methods, and a debugger steps through each one-line member.
- **A port keeps v1's structure** to keep v1's speed. While v1 shares a body, it can't be restructured around `RDMol`'s flat arrays.

## What would change the design

- **Once v1's functions take `RDMol` and `ROMol` is retired**, the templates need only `RDMol`. v1's specializations of `MolAccessor` and the handles, the conversions, and the v1 comparisons go, and the bodies can be rewritten for flat arrays (README-v2.md's "Temporary code").
- **If upstream won't carry `Shared/` in v1's tree**, the fallback is a v2 copy of each body. Each upstream change to a v1 file with a v2 copy would then be ported by hand, with a CI check that flags such changes.
- **If upstream wants legacy modes in v2**, `hasLegacyModes` becomes `true` for `RDMol`. The shared bodies keep v1's legacy branches, so they build for v2 as they are. v2-only code, such as the fingerprints' label checks, would need legacy paths of its own.
- **If an algorithm's speed matters more for v2 than for v1**, it can move out of `Shared/` into a v2-only implementation, with the v1-versus-v2 comparisons kept as the guard.

Open questions for review:
- Should `hasLegacyModes` stay one trait, or become one per switch if some legacy modes are worth keeping?
- Should a body that differs between the types by more than a member or a trait be shared at all, or split into a v2 implementation?
- Is internal linkage worth the code size, or should a body that several files call get one explicit instantiation per type?
