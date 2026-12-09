//
//  Copyright (C) 2018-2026 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Fingerprints/Shared/FingerprintJSON.h
//! The JSON layout of a fingerprint generator, which v1's and v2's
//! generatorToJSON and generatorFromJSON share. The arguments are v1's
//! classes in both versions; each version builds its own environment and
//! invariant generators from the type names the JSON holds.
#ifndef RD_FINGERPRINTS_SHARED_FINGERPRINTJSON_H
#define RD_FINGERPRINTS_SHARED_FINGERPRINTJSON_H

#include <GraphMol/Fingerprints/AtomPairGenerator.h>
#include <GraphMol/Fingerprints/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/MorganGenerator.h>
#include <GraphMol/Fingerprints/RDKitFPGenerator.h>
#include <GraphMol/Fingerprints/TopologicalTorsionGenerator.h>
#include <RDGeneral/Exceptions.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/algorithm/string/trim.hpp>
#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>
#include <RDGeneral/BoostEndInclude.h>

#include <memory>
#include <sstream>
#include <string>

namespace RDKit::Shared::FingerprintJSON {
namespace {

//! Writes a generator's parts under v1's keys. The invariant generators may
//! be null.
template <class EnvGenerator, class AtomInvGenerator, class BondInvGenerator>
void generatorToJSON(boost::property_tree::ptree &pt,
                     const FingerprintArguments &arguments,
                     const EnvGenerator &envGenerator,
                     const AtomInvGenerator *atomInvGenerator,
                     const BondInvGenerator *bondInvGenerator) {
  pt.put("name", "FingerprintGenerator");
  boost::property_tree::ptree argsNode;
  arguments.toJSON(argsNode);
  pt.add_child("fingerprintArguments", argsNode);
  boost::property_tree::ptree envGenNode;
  envGenerator.toJSON(envGenNode);
  pt.add_child("atomEnvironmentGenerator", envGenNode);
  if (atomInvGenerator) {
    boost::property_tree::ptree atomInvGenNode;
    atomInvGenerator->toJSON(atomInvGenNode);
    pt.add_child("atomInvariantsGenerator", atomInvGenNode);
  }
  if (bondInvGenerator) {
    boost::property_tree::ptree bondInvGenNode;
    bondInvGenerator->toJSON(bondInvGenNode);
    pt.add_child("bondInvariantsGenerator", bondInvGenNode);
  }
}

//! The JSON text of \c pt, on one line.
inline std::string toString(const boost::property_tree::ptree &pt) {
  std::ostringstream buf;
  boost::property_tree::write_json(buf, pt, false);
  auto str = buf.str();
  boost::algorithm::trim(str);
  return str;
}

//! The arguments of the type the JSON names, which v1 and v2 share.
inline std::unique_ptr<FingerprintArguments> argumentsNamed(
    const std::string &type) {
  if (type == "MorganArguments") {
    return std::make_unique<MorganFingerprint::MorganArguments>();
  } else if (type == "RDKitFPArguments") {
    return std::make_unique<RDKitFP::RDKitFPArguments>();
  } else if (type == "AtomPairArguments") {
    return std::make_unique<AtomPair::AtomPairArguments>();
  } else if (type == "TopologicalTorsionArguments") {
    return std::make_unique<TopologicalTorsion::TopologicalTorsionArguments>();
  }
  return nullptr;
}

//! Reads the part under \c key, or returns null if the JSON has none.
/*!
  \c make returns a default part of the type the JSON names, or null for a
  type it does not know; the part then reads its settings. \c kind and
  \c unknownKind name the part in the messages of the ValueErrorException
  raised for a part with no type or a type \c make does not know.
*/
template <class Part, class Make>
std::unique_ptr<Part> partFromJSON(const boost::property_tree::ptree &pt,
                                   const char *key, const char *kind,
                                   const char *unknownKind, Make make) {
  auto node = pt.get_child_optional(key);
  if (!node) {
    return nullptr;
  }
  auto typ = node->get_optional<std::string>("type");
  if (!typ) {
    throw ValueErrorException(std::string(kind) +
                              " type not specified in JSON");
  }
  std::unique_ptr<Part> part = make(*typ);
  if (!part) {
    throw ValueErrorException(std::string("Unknown ") + unknownKind +
                              " type: " + *typ);
  }
  part->fromJSON(*node);
  return part;
}

//! A generator's parts as its JSON describes them. Each is null if the
//! JSON lacks it.
template <class EnvGenerator, class AtomInvGenerator, class BondInvGenerator>
struct GeneratorParts {
  std::unique_ptr<FingerprintArguments> arguments;
  std::unique_ptr<EnvGenerator> envGenerator;
  std::unique_ptr<AtomInvGenerator> atomInvGenerator;
  std::unique_ptr<BondInvGenerator> bondInvGenerator;
};

//! Reads the parts of a generator from the JSON generatorToJSON writes.
/*!
  \c makeEnv, \c makeAtomInv, and \c makeBondInv return a default part of
  the type the JSON names, or null for a type they do not know. Raises
  ValueErrorException for a part with no type or an unknown one, and the
  parser's exception for text that is not JSON.
*/
template <class EnvGenerator, class AtomInvGenerator, class BondInvGenerator,
          class MakeEnv, class MakeAtomInv, class MakeBondInv>
GeneratorParts<EnvGenerator, AtomInvGenerator, BondInvGenerator> partsFromJSON(
    const std::string &json, MakeEnv makeEnv, MakeAtomInv makeAtomInv,
    MakeBondInv makeBondInv) {
  std::istringstream ss;
  ss.str(json);
  boost::property_tree::ptree pt;
  boost::property_tree::read_json(ss, pt);

  GeneratorParts<EnvGenerator, AtomInvGenerator, BondInvGenerator> parts;
  parts.arguments = partFromJSON<FingerprintArguments>(
      pt, "fingerprintArguments", "FingerprintArguments",
      "FingerprintArguments", argumentsNamed);
  parts.envGenerator = partFromJSON<EnvGenerator>(
      pt, "atomEnvironmentGenerator", "AtomEnvironmentGenerator",
      "AtomEnvGenerator", makeEnv);
  parts.atomInvGenerator = partFromJSON<AtomInvGenerator>(
      pt, "atomInvariantsGenerator", "AtomInvariantsGenerator",
      "AtomInvariantsGenerator", makeAtomInv);
  parts.bondInvGenerator = partFromJSON<BondInvGenerator>(
      pt, "bondInvariantsGenerator", "BondInvariantsGenerator",
      "BondInvariantsGenerator", makeBondInv);
  return parts;
}

}  // namespace
}  // namespace RDKit::Shared::FingerprintJSON

#endif
