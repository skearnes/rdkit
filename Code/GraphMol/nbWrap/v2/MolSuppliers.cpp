//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "MolSuppliers.h"

#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>

#include <GraphMol/FileParsers/MolSupplier.h>
#include <GraphMol/RDMol.h>
#include <RDBoost/python_streambuf_nb.h>
#include <RDGeneral/BadFileException.h>
#include <RDGeneral/FileParseException.h>

#include <cstdint>
#include <exception>
#include <filesystem>
#include <fstream>
#include <ios>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "MolHolder.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit::python {
namespace {

using v2::FileParsers::ForwardSDMolSupplier;
using v2::FileParsers::MolFileParserParams;
using v2::FileParsers::SDMolSupplier;

//! A binary Python file to read as a C++ stream.
/*!
  Streams swallow the errors that their buffers throw, so this one keeps an
  error, ends the stream, and leaves the caller to throw the error again.
*/
class PythonFile : public boost_adaptbx::python::streambuf {
 public:
  explicit PythonFile(nb::object &file) : streambuf(file, 'b') {}

  //! Throws the error that ended the stream, if one did, and forgets it.
  void throwError() {
    if (d_error) {
      std::rethrow_exception(std::exchange(d_error, nullptr));
    }
  }

 protected:
  int_type underflow() override {
    if (d_failed) {
      return traits_type::eof();
    }
    try {
      return streambuf::underflow();
    } catch (...) {
      d_error = std::current_exception();
      d_failed = true;
      return traits_type::eof();
    }
  }

 private:
  std::exception_ptr d_error;
  bool d_failed = false;
};

//! A supplier shared with Python, with a lock that keeps threads from reading
//! with it at once. Bindings reach the supplier only through useSupplier.
template <class Supplier>
struct SupplierHolder {
  template <class... Args>
  explicit SupplierHolder(std::unique_ptr<PythonFile> pythonFile,
                          Args &&...args)
      : file(std::move(pythonFile)), supplier(std::forward<Args>(args)...) {}

  std::mutex lock;
  //! The Python file that the supplier's stream reads, if it reads one. It is
  //! declared first so that it outlives the stream.
  std::unique_ptr<PythonFile> file;
  Supplier supplier;
};

//! Calls \c f with the supplier, one thread at a time.
/*!
  A thread never waits for the lock while it holds the GIL, which the thread
  that has the lock may need, to read a Python file or to log to Python. \c f
  runs with the GIL only if the supplier reads a Python file, and must not touch
  Python objects itself.
*/
template <class Supplier, class F>
auto useSupplier(SupplierHolder<Supplier> &holder, F &&f) {
  const nb::gil_scoped_release release;
  const std::lock_guard guard(holder.lock);
  std::optional<nb::gil_scoped_acquire> acquire;
  if (holder.file) {
    acquire.emplace();
  }
  return f(holder.supplier);
}

MolHolder *toHolder(std::unique_ptr<RDMol> mol) {
  return mol ? new MolHolder(std::move(*mol)) : nullptr;
}

//! Reads the next record, or returns null where v1's suppliers return None.
template <class Supplier>
MolHolder *nextMol(SupplierHolder<Supplier> &holder) {
  return toHolder(useSupplier(holder, [&](Supplier &supplier) {
    if (supplier.atEnd()) {
      throw nb::stop_iteration();
    }
    std::unique_ptr<RDMol> res;
    try {
      res = supplier.nextRDMol();
    } catch (const FileParseException &) {
      throw;
    } catch (...) {
      // null, as for a record that cannot be read
    }
    if (holder.file) {
      holder.file->throwError();
    }
    // As for v1, only the forward supplier leaves out a last record that is
    // blank.
    if constexpr (std::is_same_v<Supplier, ForwardSDMolSupplier>) {
      if (supplier.atEnd() && supplier.getEOFHitOnRead()) {
        throw nb::stop_iteration();
      }
    }
    return res;
  }));
}

//! Reads the record at \c idx, which counts from the end if it is negative.
MolHolder *molAt(SupplierHolder<SDMolSupplier> &holder, int idx) {
  return toHolder(useSupplier(holder, [idx](SDMolSupplier &supplier) {
    const int fromStart =
        idx < 0 ? idx + static_cast<int>(supplier.length()) : idx;
    if (fromStart < 0) {
      throw nb::index_error("invalid index");
    }
    std::unique_ptr<RDMol> res;
    try {
      res = supplier.getRDMol(fromStart);
    } catch (...) {
      if (supplier.atEnd()) {
        throw nb::index_error("invalid index");
      }
    }
    return res;
  }));
}

MolFileParserParams parserParams(bool sanitize, bool removeHs,
                                 bool strictParsing) {
  return {.sanitize = sanitize,
          .removeHs = removeHs,
          .strictParsing = strictParsing};
}

//! Adds the methods that the suppliers share.
template <class Supplier>
void defineSupplier(nb::class_<SupplierHolder<Supplier>> &supplierClass) {
  using Holder = SupplierHolder<Supplier>;
  supplierClass.def("__enter__", [](nb::handle_t<Holder> self) { return self; })
      .def(
          "__exit__",
          [](Holder &holder, nb::handle, nb::handle, nb::handle) {
            useSupplier(holder, [](Supplier &supplier) { supplier.close(); });
            return false;
          },
          "excType"_a = nb::none(), "excValue"_a = nb::none(),
          "traceback"_a = nb::none(), "Closes the file.")
      .def("__next__", nextMol<Supplier>, nb::rv_policy::take_ownership,
           "Returns the next molecule, or None if it cannot be read.")
      .def(
          "atEnd",
          [](Holder &holder) {
            return useSupplier(
                holder, [](Supplier &supplier) { return supplier.atEnd(); });
          },
          "Returns whether the last record has been read.")
      .def(
          "GetProcessPropertyLists",
          [](Holder &holder) {
            return useSupplier(holder, [](Supplier &supplier) {
              return supplier.getProcessPropertyLists();
            });
          },
          "Returns whether data fields that list a value for each atom or bond "
          "also set the atoms' or bonds' properties.")
      .def(
          "SetProcessPropertyLists",
          [](Holder &holder, bool val) {
            useSupplier(holder, [val](Supplier &supplier) {
              supplier.setProcessPropertyLists(val);
            });
          },
          "val"_a,
          "Sets whether data fields that list a value for each atom or bond "
          "also set the atoms' or bonds' properties.");
}

const char *sdMolSupplierDoc =
    R"DOC(Reads v2 Mols from an SD file, in order or by index.

Takes v1's SDMolSupplier arguments, and reads each record as MolFromMolBlock
reads a mol block, with None for one that cannot be read. The data fields become
the molecule's properties. Iterating starts at the first record.

Threads can share a supplier: each record goes to one of the threads that
iterate over it, which must not start over with iter() meanwhile.)DOC";

void defineSDMolSupplier(nb::module_ &m) {
  using Holder = SupplierHolder<SDMolSupplier>;
  auto supplier =
      nb::class_<Holder>(m, "SDMolSupplier", sdMolSupplierDoc)
          .def("__init__", [](Holder *self) { new (self) Holder(nullptr); })
          .def(
              "__init__",
              [](Holder *self, const std::filesystem::path &fileName,
                 bool sanitize, bool removeHs, bool strictParsing) {
                new (self)
                    Holder(nullptr, fileName.string(),
                           parserParams(sanitize, removeHs, strictParsing));
              },
              "fileName"_a, "sanitize"_a = true, "removeHs"_a = true,
              "strictParsing"_a = true);
  defineSupplier(supplier);
  supplier
      .def(
          "__iter__",
          [](nb::handle_t<Holder> self) {
            useSupplier(nb::cast<Holder &>(self),
                        [](SDMolSupplier &supplier) { supplier.reset(); });
            return self;
          },
          "Returns the supplier, back at the first record.")
      .def("__getitem__", molAt, "idx"_a, nb::rv_policy::take_ownership)
      .def("__len__",
           [](Holder &holder) {
             return useSupplier(holder, [](SDMolSupplier &supplier) {
               return supplier.length();
             });
           })
      .def(
          "reset",
          [](Holder &holder) {
            useSupplier(holder,
                        [](SDMolSupplier &supplier) { supplier.reset(); });
          },
          "Returns to the first record.")
      .def(
          "SetData",
          [](Holder &holder, const std::variant<std::string, nb::bytes> &data,
             bool sanitize, bool removeHs, bool strictParsing) {
            std::string text;
            if (const auto *str = std::get_if<std::string>(&data)) {
              text = *str;
            } else {
              const auto &bytes = std::get<nb::bytes>(data);
              text.assign(bytes.c_str(), bytes.size());
            }
            const auto params = parserParams(sanitize, removeHs, strictParsing);
            useSupplier(holder, [&](SDMolSupplier &supplier) {
              supplier.setData(text, params);
            });
          },
          "data"_a, "sanitize"_a = true, "removeHs"_a = true,
          "strictParsing"_a = true,
          "Reads from a str or bytes that holds an SD file's contents.")
      .def(
          "_SetStreamIndices",
          [](Holder &holder, const std::vector<std::int64_t> &locs) {
            const std::vector<std::streampos> positions(locs.begin(),
                                                        locs.end());
            useSupplier(holder, [&](SDMolSupplier &supplier) {
              supplier.setStreamIndices(positions);
            });
          },
          "locs"_a,
          "Sets where each record starts, in bytes from the start of the file, "
          "without checking.")
      .def(
          "GetItemText",
          [](Holder &holder, unsigned int index) {
            return useSupplier(holder, [index](SDMolSupplier &supplier) {
              return supplier.getItemText(index);
            });
          },
          "index"_a, "Returns a record's text.");
}

const char *forwardSDMolSupplierDoc =
    R"DOC(Reads v2 Mols from an SD file in order, once.

Takes v1's ForwardSDMolSupplier arguments: the name of a file or a binary Python
file object, such as one from gzip.open. Reads records as SDMolSupplier does. An
error that the file object raises ends the iteration.)DOC";

void defineForwardSDMolSupplier(nb::module_ &m) {
  using Holder = SupplierHolder<ForwardSDMolSupplier>;
  auto supplier =
      nb::class_<Holder>(m, "ForwardSDMolSupplier", forwardSDMolSupplierDoc)
          .def(
              "__init__",
              [](Holder *self, const std::filesystem::path &filename,
                 bool sanitize, bool removeHs, bool strictParsing) {
                auto stream = std::make_unique<std::ifstream>(
                    filename, std::ios_base::binary);
                if (!*stream) {
                  throw BadFileException("Bad input file " + filename.string());
                }
                new (self)
                    Holder(nullptr, stream.release(), true,
                           parserParams(sanitize, removeHs, strictParsing));
              },
              "filename"_a, "sanitize"_a = true, "removeHs"_a = true,
              "strictParsing"_a = true)
          .def(
              "__init__",
              [](Holder *self, nb::object fileobj, bool sanitize, bool removeHs,
                 bool strictParsing) {
                auto file = std::make_unique<PythonFile>(fileobj);
                auto stream = std::make_unique<PythonFile::istream>(*file);
                new (self)
                    Holder(std::move(file), stream.release(), true,
                           parserParams(sanitize, removeHs, strictParsing));
              },
              "fileobj"_a, "sanitize"_a = true, "removeHs"_a = true,
              "strictParsing"_a = true);
  defineSupplier(supplier);
  supplier.def("__iter__", [](nb::handle_t<Holder> self) { return self; })
      .def(
          "GetEOFHitOnRead",
          [](Holder &holder) {
            return useSupplier(holder, [](ForwardSDMolSupplier &supplier) {
              return supplier.getEOFHitOnRead();
            });
          },
          "Returns whether the file ended within the last record read.");
}

}  // namespace

void defineMolSuppliers(nb::module_ &m) {
  defineSDMolSupplier(m);
  defineForwardSDMolSupplier(m);
}

}  // namespace RDKit::python
