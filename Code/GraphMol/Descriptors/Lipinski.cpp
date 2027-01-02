//
//  Copyright (C) 2011-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <GraphMol/RDKitBase.h>
#include <GraphMol/MolAccess.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/RDMolAccess.h>
#include <GraphMol/Bridgeheads.h>
#include <GraphMol/Descriptors/MolDescriptors.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <RDGeneral/types.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/dynamic_bitset.hpp>
#include <boost/flyweight.hpp>
#include <boost/flyweight/key_value.hpp>
#include <boost/flyweight/no_tracking.hpp>
#include <RDGeneral/BoostEndInclude.h>

#include <memory>
#include <string>
#include <type_traits>
#include <vector>

namespace {
class ss_matcher {
 public:
  ss_matcher(const std::string &pattern) : m_pattern(pattern) {
    m_needCopies = (pattern.find_first_of("$") != std::string::npos);
    RDKit::RWMol *p = RDKit::SmartsToMol(pattern);
    m_matcher = p;
    POSTCONDITION(m_matcher, "no matcher");
  };
  const RDKit::ROMol *getMatcher() const { return m_matcher; };
  std::vector<RDKit::MatchVectType> getMatches(const RDKit::ROMol &mol) const {
    PRECONDITION(m_matcher, "no matcher");
    std::vector<RDKit::MatchVectType> matches;
    // This is an ugly one. Recursive queries aren't thread safe.
    // Unfortunately we have to take a performance hit here in order
    // to guarantee thread safety
    if (m_needCopies) {
      const RDKit::ROMol nm(*(m_matcher), true);
      RDKit::SubstructMatch(mol, nm, matches);
    } else {
      const RDKit::ROMol &nm = *m_matcher;
      RDKit::SubstructMatch(mol, nm, matches);
    }
    return matches;
  }
  unsigned int countMatches(const RDKit::ROMol &mol) const {
    return getMatches(mol).size();
  }
  ~ss_matcher() { delete m_matcher; };

 private:
  ss_matcher() : m_pattern("") {};
  std::string m_pattern;
  bool m_needCopies{false};
  const RDKit::ROMol *m_matcher{nullptr};
};

//! ss_matcher for an RDMol, whose searches do not write to the query, so
//! threads share one without copies.
class rdmol_ss_matcher {
 public:
  rdmol_ss_matcher(const std::string &pattern)
      : m_matcher(RDKit::v2::SmilesParse::RDMolFromSmarts(pattern)) {
    POSTCONDITION(m_matcher, "no matcher");
  }
  std::vector<RDKit::MatchVectType> getMatches(const RDKit::RDMol &mol) const {
    return RDKit::SubstructMatch(mol, *m_matcher);
  }
  unsigned int countMatches(const RDKit::RDMol &mol) const {
    return RDKit::SubstructMatchCount(mol, *m_matcher);
  }

 private:
  std::unique_ptr<const RDKit::RDMol> m_matcher;
};
}  // namespace

//! A pattern to search molecules of type \c Mol for.
template <class Mol>
using pattern_flyweight = boost::flyweight<
    boost::flyweights::key_value<
        std::string, std::conditional_t<
                         std::is_same_v<std::remove_const_t<Mol>, RDKit::RDMol>,
                         rdmol_ss_matcher, ss_matcher>>,
    boost::flyweights::no_tracking>;
#define SMARTSCOUNTFUNC(nm, pattern, vers)         \
  const std::string nm##Version = vers;            \
  unsigned int calc##nm(const RDKit::ROMol &mol) { \
    pattern_flyweight<RDKit::ROMol> m(pattern);    \
    return m.get().countMatches(mol);              \
  }                                                \
  unsigned int calc##nm(const RDKit::RDMol &mol) { \
    pattern_flyweight<RDKit::RDMol> m(pattern);    \
    return m.get().countMatches(mol);              \
  }                                                \
  extern int no_such_variable

//! Defines \c func for each molecule type, from its template on MolHandle.
#define MOLFUNC(func)                                                  \
  unsigned int func(const ROMol &mol) { return func(MolHandle(mol)); } \
  unsigned int func(const RDMol &mol) { return func(MolHandle(mol)); } \
  extern int no_such_variable

namespace RDKit {
using Shared::MolHandle;
namespace Descriptors {

template <class Mol>
unsigned int calcLipinskiHBA(MolHandle<Mol> mol) {
  unsigned int res = 0;
  for (const auto atom : mol.atoms()) {
    if (atom->getAtomicNum() == 7 || atom->getAtomicNum() == 8) {
      ++res;
    }
  }
  return res;
}
MOLFUNC(calcLipinskiHBA);

template <class Mol>
unsigned int calcLipinskiHBD(MolHandle<Mol> mol) {
  unsigned int res = 0;
  for (const auto atom : mol.atoms()) {
    if (atom->getAtomicNum() == 7 || atom->getAtomicNum() == 8) {
      res += atom->getTotalNumHs(true);
    }
  }
  return res;
}
MOLFUNC(calcLipinskiHBD);

namespace {
#ifdef RDK_USE_STRICT_ROTOR_DEFINITION
const NumRotatableBondsOptions DefaultStrictDefinition = Strict;
#else
const NumRotatableBondsOptions DefaultStrictDefinition = NonStrict;
#endif
}  // namespace

const std::string NumRotatableBondsVersion = "3.2.0";
template <class Mol>
unsigned int calcNumRotatableBonds(MolHandle<Mol> mol,
                                   NumRotatableBondsOptions strict) {
  if (strict == Default) {
    strict = DefaultStrictDefinition;
  }

  if (strict == NonStrict) {
    std::string pattern = "[!$(*#*)&!D1]-,:;!@[!$(*#*)&!D1]";
    pattern_flyweight<Mol> m(pattern);
    return m.get().countMatches(mol);
  } else if (strict == Strict) {
    std::string strict_pattern =
        "[!$(*#*)&!D1&!$(C(F)(F)F)&!$(C(Cl)(Cl)Cl)&!$(C(Br)(Br)Br)&!$(C([CH3])("
        "[CH3])[CH3])&!$([CH3])&!$([CD3](=[N,O,S])-!@[#7,O,S!D1])&!$([#7,O,S!D1]-!@[CD3]="
        "[N,O,S])&!$([CD3](=[N+])-!@[#7!D1])&!$([#7!D1]-!@[CD3]=[N+])]-,:;!@[!$"
        "(*#*)&!D1&!$(C(F)(F)F)&!$(C(Cl)(Cl)Cl)&!$(C(Br)(Br)Br)&!$(C([CH3])(["
        "CH3])[CH3])&!$([CH3])]";
    pattern_flyweight<Mol> m(strict_pattern);
    return m.get().countMatches(mol);
  } else {
    // Major changes in definition relative to the original GPS calculator:
    //   Bonds linking ring systems:
    //     - Single bonds between aliphatic ring Cs are always rotatable. This
    //     means that the
    //       central bond in CC1CCCC(C)C1-C1C(C)CCCC1C is now considered
    //       rotatable; it was not
    //       before.
    //     - Heteroatoms in the linked rings no longer affect whether or not the
    //     linking bond
    //       is rotatable
    //     - the linking bond in systems like Cc1cccc(C)c1-c1c(C)cccc1 is now
    //     considered
    //       non-rotatable
    pattern_flyweight<Mol> rotBonds_matcher(
        "[!$([D1&!#1])]-,:;!@[!$([D1&!#1])]");
    pattern_flyweight<Mol> nonRingAmides_matcher("[C&!R](=O)NC");
    pattern_flyweight<Mol> symRings_matcher(
        "[a;r6;$(a(-,:;!@[a;r6])(a[!#1])a[!#1])]-,:;!@[a;r6;$(a(-,:;!@[a;r6])("
        "a[!#1])a)]");
    pattern_flyweight<Mol> terminalTripleBonds_matcher("C#[#6,#7]");

    // initialize to the number of bonds matching the base pattern:
    int res = rotBonds_matcher.get().countMatches(mol);
    if (!res) {
      return 0;
    }

    // remove symmetrical rings:
    res -= symRings_matcher.get().countMatches(mol);
    if (res < 0) {
      res = 0;
    }

    // remove triple bonds
    res -= terminalTripleBonds_matcher.get().countMatches(mol);
    if (res < 0) {
      res = 0;
    }

    // removing amides is more complex
    boost::dynamic_bitset<> atomsSeen(mol.getNumAtoms());
    for (const auto &iv : nonRingAmides_matcher.get().getMatches(mol)) {
      bool distinct = true;
      for (const auto &mIt : iv) {
        if (atomsSeen[mIt.second]) {
          distinct = false;
        }
        atomsSeen.set(mIt.second);
      }
      if (distinct && res > 0) {
        --res;
      }
    }

    if (res < 0) {
      res = 0;
    }
    return static_cast<unsigned int>(res);
  }
}
unsigned int calcNumRotatableBonds(const ROMol &mol,
                                   NumRotatableBondsOptions strict) {
  return calcNumRotatableBonds(MolHandle(mol), strict);
}
unsigned int calcNumRotatableBonds(const RDMol &mol,
                                   NumRotatableBondsOptions strict) {
  return calcNumRotatableBonds(MolHandle(mol), strict);
}

unsigned int calcNumRotatableBonds(const ROMol &mol, bool strict) {
  return calcNumRotatableBonds(mol, (strict) ? Strict : NonStrict);
}
unsigned int calcNumRotatableBonds(const RDMol &mol, bool strict) {
  return calcNumRotatableBonds(mol, (strict) ? Strict : NonStrict);
}

// SMARTSCOUNTFUNC(NumHBD,
// "[$([N;!H0;v3]),$([N;!H0;+1;v4]),$([O,S;H1;+0]),$([n;H1;+0])]","2.0.1" ) ;
SMARTSCOUNTFUNC(NumHBD, "[N&!H0&v3,N&!H0&+1&v4,O&H1&+0,S&H1&+0,n&H1&+0]",
                "2.0.1");
SMARTSCOUNTFUNC(NumHBA,
                "[$([O,S;H1;v2]-[!$(*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),$("
                "[N;v3;!$(N-*=!@[O,N,P,S])]),$([nH0X2,o,s;+0])]",
                "2.0.2");
SMARTSCOUNTFUNC(NumHeteroatoms, "[!#6;!#1]", "1.0.1");
SMARTSCOUNTFUNC(NumAmideBonds, "C(=[O;!R])N", "1.0.0");

const std::string NumRingsVersion = "1.0.1";
template <class Mol>
unsigned int calcNumRings(MolHandle<Mol> mol) {
  return mol.getRingInfo()->numRings();
}
MOLFUNC(calcNumRings);

const std::string FractionCSP3Version = "1.0.0";
template <class Mol>
double calcFractionCSP3(MolHandle<Mol> mol) {
  unsigned int nCSP3 = 0;
  unsigned int nC = 0;
  for (const auto at : mol.atoms()) {
    if (at->getAtomicNum() == 6) {
      ++nC;
      if (at->getTotalDegree() == 4) {
        ++nCSP3;
      }
    }
  }
  if (!nC) {
    return 0;
  }
  return static_cast<double>(nCSP3) / nC;
}
double calcFractionCSP3(const ROMol &mol) {
  return calcFractionCSP3(MolHandle(mol));
}
double calcFractionCSP3(const RDMol &mol) {
  return calcFractionCSP3(MolHandle(mol));
}

const std::string NumHeterocyclesVersion = "1.0.0";
template <class Mol>
unsigned int calcNumHeterocycles(MolHandle<Mol> mol) {
  unsigned int res = 0;
  for (const auto &iv : mol.getRingInfo()->atomRings()) {
    for (auto i : iv) {
      if (mol.getAtomWithIdx(i)->getAtomicNum() != 6) {
        ++res;
        break;
      }
    }
  }
  return res;
}
MOLFUNC(calcNumHeterocycles);
const std::string NumAromaticRingsVersion = "1.0.0";
template <class Mol>
unsigned int calcNumAromaticRings(MolHandle<Mol> mol) {
  unsigned int res = 0;
  for (const auto &iv : mol.getRingInfo()->bondRings()) {
    ++res;
    for (auto i : iv) {
      if (!mol.getBondWithIdx(i)->getIsAromatic()) {
        --res;
        break;
      }
    }
  }
  return res;
}
MOLFUNC(calcNumAromaticRings);
const std::string NumSaturatedRingsVersion = "1.0.0";
template <class Mol>
unsigned int calcNumSaturatedRings(MolHandle<Mol> mol) {
  unsigned int res = 0;
  for (const auto &iv : mol.getRingInfo()->bondRings()) {
    ++res;
    for (int i : iv) {
      if (mol.getBondWithIdx(i)->getBondType() != Bond::SINGLE ||
          mol.getBondWithIdx(i)->getIsAromatic()) {
        --res;
        break;
      }
    }
  }
  return res;
}
MOLFUNC(calcNumSaturatedRings);
const std::string NumAliphaticRingsVersion = "1.0.0";
template <class Mol>
unsigned int calcNumAliphaticRings(MolHandle<Mol> mol) {
  unsigned int res = 0;
  for (const auto &iv : mol.getRingInfo()->bondRings()) {
    for (auto i : iv) {
      if (!mol.getBondWithIdx(i)->getIsAromatic()) {
        ++res;
        break;
      }
    }
  }
  return res;
}
MOLFUNC(calcNumAliphaticRings);
const std::string NumAromaticHeterocyclesVersion = "1.0.0";
template <class Mol>
unsigned int calcNumAromaticHeterocycles(MolHandle<Mol> mol) {
  unsigned int res = 0;
  for (const auto &iv : mol.getRingInfo()->bondRings()) {
    bool countIt = false;
    for (auto i : iv) {
      if (!mol.getBondWithIdx(i)->getIsAromatic()) {
        countIt = false;
        break;
      }
      // we're checking each atom twice, which is kind of doofy, but this
      // function is hopefully not going to be a big time sink.
      if (!countIt &&
          (mol.getBondWithIdx(i)->getBeginAtom()->getAtomicNum() != 6 ||
           mol.getBondWithIdx(i)->getEndAtom()->getAtomicNum() != 6)) {
        countIt = true;
      }
    }
    if (countIt) {
      ++res;
    }
  }
  return res;
}
MOLFUNC(calcNumAromaticHeterocycles);
const std::string NumAromaticCarbocyclesVersion = "1.0.0";
template <class Mol>
unsigned int calcNumAromaticCarbocycles(MolHandle<Mol> mol) {
  unsigned int res = 0;
  for (const auto &iv : mol.getRingInfo()->bondRings()) {
    bool countIt = true;
    for (auto i : iv) {
      if (!mol.getBondWithIdx(i)->getIsAromatic()) {
        countIt = false;
        break;
      }
      // we're checking each atom twice, which is kind of doofy, but this
      // function is hopefully not going to be a big time sync.
      if (mol.getBondWithIdx(i)->getBeginAtom()->getAtomicNum() != 6 ||
          mol.getBondWithIdx(i)->getEndAtom()->getAtomicNum() != 6) {
        countIt = false;
        break;
      }
    }
    if (countIt) {
      ++res;
    }
  }
  return res;
}
MOLFUNC(calcNumAromaticCarbocycles);
const std::string NumAliphaticHeterocyclesVersion = "1.0.0";
template <class Mol>
unsigned int calcNumAliphaticHeterocycles(MolHandle<Mol> mol) {
  unsigned int res = 0;
  for (const auto &iv : mol.getRingInfo()->bondRings()) {
    bool hasAliph = false;
    bool hasHetero = false;
    for (auto i : iv) {
      if (!mol.getBondWithIdx(i)->getIsAromatic()) {
        hasAliph = true;
      }
      // we're checking each atom twice, which is kind of doofy, but this
      // function is hopefully not going to be a big time sink.
      if (!hasHetero &&
          (mol.getBondWithIdx(i)->getBeginAtom()->getAtomicNum() != 6 ||
           mol.getBondWithIdx(i)->getEndAtom()->getAtomicNum() != 6)) {
        hasHetero = true;
      }
    }
    if (hasHetero && hasAliph) {
      ++res;
    }
  }
  return res;
}
MOLFUNC(calcNumAliphaticHeterocycles);
const std::string NumAliphaticCarbocyclesVersion = "1.0.0";
template <class Mol>
unsigned int calcNumAliphaticCarbocycles(MolHandle<Mol> mol) {
  unsigned int res = 0;
  for (const auto &iv : mol.getRingInfo()->bondRings()) {
    bool hasAliph = false;
    bool hasHetero = false;
    for (auto i : iv) {
      if (!mol.getBondWithIdx(i)->getIsAromatic()) {
        hasAliph = true;
      }
      // we're checking each atom twice, which is kind of doofy, but this
      // function is hopefully not going to be a big time sync.
      if (mol.getBondWithIdx(i)->getBeginAtom()->getAtomicNum() != 6 ||
          mol.getBondWithIdx(i)->getEndAtom()->getAtomicNum() != 6) {
        hasHetero = true;
        break;
      }
    }
    if (hasAliph && !hasHetero) {
      ++res;
    }
  }
  return res;
}
MOLFUNC(calcNumAliphaticCarbocycles);
const std::string NumSaturatedHeterocyclesVersion = "1.0.0";
template <class Mol>
unsigned int calcNumSaturatedHeterocycles(MolHandle<Mol> mol) {
  unsigned int res = 0;
  for (const auto &iv : mol.getRingInfo()->bondRings()) {
    bool countIt = false;
    for (auto i : iv) {
      if (mol.getBondWithIdx(i)->getBondType() != Bond::SINGLE ||
          mol.getBondWithIdx(i)->getIsAromatic()) {
        countIt = false;
        break;
      }
      // we're checking each atom twice, which is kind of doofy, but this
      // function is hopefully not going to be a big time sync.
      if (!countIt &&
          (mol.getBondWithIdx(i)->getBeginAtom()->getAtomicNum() != 6 ||
           mol.getBondWithIdx(i)->getEndAtom()->getAtomicNum() != 6)) {
        countIt = true;
      }
    }
    if (countIt) {
      ++res;
    }
  }
  return res;
}
MOLFUNC(calcNumSaturatedHeterocycles);
const std::string NumSaturatedCarbocyclesVersion = "1.0.0";
template <class Mol>
unsigned int calcNumSaturatedCarbocycles(MolHandle<Mol> mol) {
  unsigned int res = 0;
  for (const auto &iv : mol.getRingInfo()->bondRings()) {
    bool countIt = true;
    for (auto i : iv) {
      if (mol.getBondWithIdx(i)->getBondType() != Bond::SINGLE ||
          mol.getBondWithIdx(i)->getIsAromatic()) {
        countIt = false;
        break;
      }
      // we're checking each atom twice, which is kind of doofy, but this
      // function is hopefully not going to be a big time sync.
      if (mol.getBondWithIdx(i)->getBeginAtom()->getAtomicNum() != 6 ||
          mol.getBondWithIdx(i)->getEndAtom()->getAtomicNum() != 6) {
        countIt = false;
        break;
      }
    }
    if (countIt) {
      ++res;
    }
  }
  return res;
}
MOLFUNC(calcNumSaturatedCarbocycles);

const std::string NumSpiroAtomsVersion = "1.0.0";
namespace {
unsigned int countSpiroAtoms(const RingInfo *rInfo,
                             std::vector<unsigned int> *atoms) {
  std::vector<unsigned int> lAtoms;
  if (!atoms) {
    atoms = &lAtoms;
  }

  const auto atomRings = rInfo->atomRings();
  for (unsigned int i = 0; i < atomRings.size(); ++i) {
    const auto &ri = atomRings[i];
    for (unsigned int j = i + 1; j < atomRings.size(); ++j) {
      const auto &rj = atomRings[j];
      // EFF: using intersect here does more work and memory allocation than is
      // required
      INT_VECT inter;
      for (const auto atomIdx : ri) {
        if (std::find(rj.begin(), rj.end(), atomIdx) != rj.end()) {
          inter.push_back(atomIdx);
        }
      }
      if (inter.size() == 1) {
        if (std::find(atoms->begin(), atoms->end(), inter[0]) == atoms->end()) {
          atoms->push_back(inter[0]);
        }
      }
    }
  }
  return atoms->size();
}
}  // namespace
unsigned int calcNumSpiroAtoms(const ROMol &mol,
                               std::vector<unsigned int> *atoms) {
  if (!mol.getRingInfo() || !mol.getRingInfo()->isSssrOrBetter()) {
    MolOps::findSSSR(mol);
  }
  return countSpiroAtoms(mol.getRingInfo(), atoms);
}
unsigned int calcNumSpiroAtoms(const RDMol &mol,
                               std::vector<unsigned int> *atoms) {
  if (!mol.getRingInfo().isSssrOrBetter()) {
    RDMol withRings(mol);
    MolOps::findSSSR(withRings);
    return countSpiroAtoms(&withRings.getRingInfo(), atoms);
  }
  return countSpiroAtoms(&mol.getRingInfo(), atoms);
}

const std::string NumBridgeheadAtomsVersion = "3.0.0";
template <class Mol>
unsigned int calcNumBridgeheadAtoms(MolHandle<Mol> mol,
                                    std::vector<unsigned int> *atoms) {
  auto res = MolOps::findBridgeheadAtoms(mol.mol());
  if (atoms) {
    atoms->clear();
    atoms->insert(atoms->end(), res.begin(), res.end());
  }
  return res.size();
}
unsigned int calcNumBridgeheadAtoms(const ROMol &mol,
                                    std::vector<unsigned int> *atoms) {
  return calcNumBridgeheadAtoms(MolHandle(mol), atoms);
}
unsigned int calcNumBridgeheadAtoms(const RDMol &mol,
                                    std::vector<unsigned int> *atoms) {
  return calcNumBridgeheadAtoms(MolHandle(mol), atoms);
}

const std::string NumAtomStereoCentersVersion = "1.0.1";
template <class Mol>
unsigned int numAtomStereoCenters(MolHandle<Mol> mol) {
  std::unique_ptr<std::remove_const_t<Mol>> tmol;
  const auto *mptr = &mol.mol();
  if (!mol.isStereochemDone()) {
    tmol.reset(new std::remove_const_t<Mol>(mol.mol()));
    constexpr bool cleanIt = true;
    constexpr bool force = true;
    constexpr bool flagPossible = true;
    MolOps::assignStereochemistry(*tmol, cleanIt, force, flagPossible);
    mptr = tmol.get();
  }

  unsigned int res = 0;
  for (const auto atom : MolHandle(*mptr).atoms()) {
    if (atom->hasProp(common_properties::_ChiralityPossible)) {
      ++res;
    }
  }
  return res;
}
MOLFUNC(numAtomStereoCenters);

const std::string NumUnspecifiedAtomStereoCentersVersion = "1.0.1";
template <class Mol>
unsigned int numUnspecifiedAtomStereoCenters(MolHandle<Mol> mol) {
  std::unique_ptr<std::remove_const_t<Mol>> tmol;
  const auto *mptr = &mol.mol();
  if (!mol.isStereochemDone()) {
    tmol.reset(new std::remove_const_t<Mol>(mol.mol()));
    constexpr bool cleanIt = true;
    constexpr bool force = true;
    constexpr bool flagPossible = true;
    MolOps::assignStereochemistry(*tmol, cleanIt, force, flagPossible);
    mptr = tmol.get();
  }

  unsigned int res = 0;
  for (const auto atom : MolHandle(*mptr).atoms()) {
    if (atom->hasProp(common_properties::_ChiralityPossible) &&
        atom->getChiralTag() == Atom::CHI_UNSPECIFIED) {
      ++res;
    }
  }
  return res;
}
MOLFUNC(numUnspecifiedAtomStereoCenters);

}  // end of namespace Descriptors
}  // end of namespace RDKit
