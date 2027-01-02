//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "MolWriters.h"

#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <GraphMol/FileParsers/MolWriters.h>
#include <GraphMol/RDMol.h>
#include <RDGeneral/Exceptions.h>

#include <filesystem>
#include <mutex>
#include <sstream>
#include <string>
#include <utility>

#include "MolHolder.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {

namespace {

//! An SDWriter shared with Python, with a lock that keeps threads from writing
//! with it at once. Bindings reach the writer only through useWriter.
struct WriterHolder {
  explicit WriterHolder(const std::string &fileName) : writer(fileName) {}
  explicit WriterHolder(nb::object pythonFile)
      : file(std::move(pythonFile)), writer(&text, false) {}

  std::mutex lock;
  //! The Python file to write to, or null for a file that the writer opened.
  nb::object file;
  //! What the writer has written for the Python file, which cannot be reached
  //! without the GIL. It is declared first so that it outlives the writer.
  std::ostringstream text;
  SDWriter writer;
};

//! Calls \c f with the writer, one thread at a time.
/*!
  A thread never waits for the lock while it holds the GIL, which the thread
  that has the lock may need, to write to a Python file or to log to Python.
  \c f runs without the GIL.
*/
template <class F>
auto useWriter(WriterHolder &holder, F &&f) {
  const nb::gil_scoped_release release;
  const std::lock_guard guard(holder.lock);
  return f(holder.writer);
}

//! Stands for the release of the GIL where the caller has released it.
struct GilIsReleased {
  GilIsReleased() {}
};

void write(WriterHolder &holder, MolHolder &molHolder, int confId) {
  useWriter(holder, [&](SDWriter &writer) {
    // A call that failed may have left part of a record.
    holder.text.str("");
    detail::readMol<GilIsReleased>(
        molHolder, [&](const RDMol &mol) { writer.write(mol, confId); });
    if (holder.file.is_valid()) {
      const auto text = holder.text.str();
      const nb::gil_scoped_acquire acquire;
      holder.file.attr("write")(nb::str(text.data(), text.size()));
    }
  });
}

//! Opens a writer for a Python file.
/*!
  \throws ValueErrorException for a file that does not take text, as v1's
  SDWriter does.
*/
void openPythonFile(WriterHolder *self, nb::object file) {
  if (!nb::isinstance(file, nb::module_::import_("io").attr("TextIOBase"))) {
    throw ValueErrorException(
        "Need a text mode file object like StringIO or a file opened with mode "
        "'t'");
  }
  new (self) WriterHolder(std::move(file));
}

//! Writes what the writer and its file hold in memory to the file.
void flush(WriterHolder &holder) {
  useWriter(holder, [](SDWriter &writer) { writer.flush(); });
  if (holder.file.is_valid()) {
    holder.file.attr("flush")();
  }
}

const char *sdWriterDoc =
    R"DOC(Writes v2 Mols to an SD file.

Takes v1's SDWriter arguments: the name of a file, or a Python file object that
takes text, such as one from gzip.open with mode "wt". Writes each molecule as
MolToMolBlock does, and its properties, or those named with SetProps.

Threads can share a writer, which writes one record at a time.)DOC";

}  // namespace

void defineMolWriters(nb::module_ &m) {
  nb::class_<WriterHolder>(m, "SDWriter", sdWriterDoc)
      .def(
          "__init__",
          [](WriterHolder *self, const std::filesystem::path &fileName) {
            new (self) WriterHolder(fileName.string());
          },
          "fileName"_a)
      .def("__init__", openPythonFile, "fileObj"_a)
      .def("__enter__", [](nb::handle_t<WriterHolder> self) { return self; })
      .def(
          "__exit__",
          [](WriterHolder &holder, nb::handle, nb::handle, nb::handle) {
            useWriter(holder, [](SDWriter &writer) { writer.close(); });
            return false;
          },
          "excType"_a = nb::none(), "excValue"_a = nb::none(),
          "traceback"_a = nb::none(), "Closes the writer.")
      .def(
          "SetProps",
          [](WriterHolder &holder, const STR_VECT &props) {
            useWriter(holder,
                      [&props](SDWriter &writer) { writer.setProps(props); });
          },
          "props"_a,
          "Sets which of the molecules' properties to write. An empty list "
          "stands for all but computed ones.")
      .def("write", write, "mol"_a, "confId"_a = -1,
           "Writes a molecule with the conformer that has the ID confId.")
      .def("flush", flush, "Writes what is held in memory to the file.")
      .def(
          "close",
          [](WriterHolder &holder) {
            useWriter(holder, [](SDWriter &writer) { writer.close(); });
          },
          "Closes a file that the writer opened. The writer cannot write after "
          "this.")
      .def(
          "NumMols",
          [](WriterHolder &holder) {
            return useWriter(holder,
                             [](SDWriter &writer) { return writer.numMols(); });
          },
          "Returns the number of molecules written.")
      .def(
          "SetForceV3000",
          [](WriterHolder &holder, bool val) {
            useWriter(holder,
                      [val](SDWriter &writer) { writer.setForceV3000(val); });
          },
          "val"_a,
          "Sets whether to write V3000 mol blocks for molecules that fit in "
          "V2000.")
      .def(
          "GetForceV3000",
          [](WriterHolder &holder) {
            return useWriter(holder, [](SDWriter &writer) {
              return writer.getForceV3000();
            });
          },
          "Returns whether to write V3000 mol blocks for molecules that fit in "
          "V2000.")
      .def(
          "SetKekulize",
          [](WriterHolder &holder, bool val) {
            useWriter(holder,
                      [val](SDWriter &writer) { writer.setKekulize(val); });
          },
          "val"_a, "Sets whether to write Kekule structures.")
      .def(
          "GetKekulize",
          [](WriterHolder &holder) {
            return useWriter(
                holder, [](SDWriter &writer) { return writer.getKekulize(); });
          },
          "Returns whether to write Kekule structures.")
      .def_static(
          "GetText",
          [](MolHolder &holder, int confId, bool kekulize, bool forceV3000,
             int molid) {
            return readMol(holder, [&](const RDMol &mol) {
              return SDWriter::getText(mol, confId, kekulize, forceV3000,
                                       molid);
            });
          },
          "mol"_a, "confId"_a = -1, "kekulize"_a = true,
          "force_v3000"_a = false, "molid"_a = -1,
          "Returns a molecule's SD record, with molid + 1 after each "
          "property's name unless molid is negative.");
}

}  // namespace RDKit::python
