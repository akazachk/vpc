/**
 * @file DisjunctionIO.cpp
 * @brief Save a disjunction to a file and load it back (see DisjunctionIO.hpp for the format)
 */
#include "DisjunctionIO.hpp"

#include <limits>
#include <vector>

#include <CoinWarmStartBasis.hpp>
#include <OsiRowCut.hpp>

#include "Disjunction.hpp"
#include "TokenIO.hpp"

using TokenIO::appendDouble;
using TokenIO::appendInt;
using TokenIO::escapeString;
using TokenIO::Tokenizer;
using TokenIO::unescapeString;

namespace {

/// One character per basis status, indexed by CoinWarmStartBasis::Status (isFree, basic, atUpperBound, atLowerBound)
const char BASIS_STATUS_CHAR[] = { 'F', 'B', 'U', 'L' };

/// A changed bound is 0 (lower bound) or 1 (upper bound)
bool checkBound(const long bound, const std::string& where, std::string& error_msg) {
  if (bound != 0 && bound != 1) {
    error_msg = where + ": changed bound " + std::to_string(bound) + " is not 0 (lower) or 1 (upper)";
    return false;
  }
  return true;
}

bool checkColumn(const long col, const int num_cols, const std::string& where, std::string& error_msg) {
  if (col < 0 || col >= num_cols) {
    error_msg = where + ": column index " + std::to_string(col) + " outside [0, " + std::to_string(num_cols) + ")";
    return false;
  }
  return true;
}

/// Append " <k> <var_1> <bound_1> <value_1> ..." for changed bounds
bool appendChanged(std::string& line, const std::vector<int>& var, const std::vector<int>& bound,
    const std::vector<double>& value, const int num_cols, const std::string& where, std::string& error_msg) {
  if (var.size() != bound.size() || var.size() != value.size()) {
    error_msg = where + ": changed_var, changed_bound, and changed_value have different sizes ("
      + std::to_string(var.size()) + ", " + std::to_string(bound.size()) + ", " + std::to_string(value.size()) + ")";
    return false;
  }
  appendInt(line, static_cast<long>(var.size()));
  for (size_t i = 0; i < var.size(); i++) {
    if (!checkColumn(var[i], num_cols, where, error_msg) || !checkBound(bound[i], where, error_msg)) return false;
    appendInt(line, var[i]);
    appendInt(line, bound[i]);
    appendDouble(line, value[i]);
  }
  return true;
}

/// Append one "INEQ ..." line per inequality
bool appendIneqs(std::string& text, const std::vector<OsiRowCut>& ineqs, const int num_cols,
    const std::string& where, std::string& error_msg) {
  for (const OsiRowCut& ineq : ineqs) {
    const int nnz = ineq.row().getNumElements();
    const int* ind = ineq.row().getIndices();
    const double* val = ineq.row().getElements();
    std::string line = "INEQ";
    appendDouble(line, ineq.lb());
    appendDouble(line, ineq.ub());
    appendInt(line, nnz);
    for (int el = 0; el < nnz; el++) {
      if (!checkColumn(ind[el], num_cols, where, error_msg)) return false;
      appendInt(line, ind[el]);
      appendDouble(line, val[el]);
    }
    text += line;
    text += '\n';
  }
  return true;
}

/// Append " 0" if there is no basis (or bases are not saved), else " 1 <num_structural> <num_artificial> S<...> A<...>"
bool appendBasis(std::string& line, const CoinWarmStart* const ws, const bool save_bases,
    const std::string& where, std::string& error_msg) {
  if (!ws || !save_bases) {
    line += " 0";
    return true;
  }
  const CoinWarmStartBasis* const basis = dynamic_cast<const CoinWarmStartBasis*>(ws);
  if (!basis) {
    error_msg = where + ": only bases of type CoinWarmStartBasis can be saved";
    return false;
  }
  const int num_struct = basis->getNumStructural();
  const int num_artif = basis->getNumArtificial();
  line += " 1";
  appendInt(line, num_struct);
  appendInt(line, num_artif);
  line += " S";
  for (int i = 0; i < num_struct; i++) {
    line += BASIS_STATUS_CHAR[static_cast<int>(basis->getStructStatus(i))];
  }
  line += " A";
  for (int i = 0; i < num_artif; i++) {
    line += BASIS_STATUS_CHAR[static_cast<int>(basis->getArtifStatus(i))];
  }
  return true;
}

bool readEscaped(Tokenizer& tk, std::string& str, const std::string& what, std::string& err) {
  std::string tok;
  if (!tk.readString(tok, what, err)) return false;
  if (!unescapeString(tok, str)) {
    err = "bad string for " + what + ": \"" + tok + "\"";
    return false;
  }
  return true;
}

bool readBool(Tokenizer& tk, bool& val, const std::string& what, std::string& err) {
  long tmp = -1;
  if (!tk.readInt(tmp, what, err)) return false;
  if (tmp != 0 && tmp != 1) {
    err = what + " must be 0 or 1, not " + std::to_string(tmp);
    return false;
  }
  val = (tmp == 1);
  return true;
}

bool readIntVal(Tokenizer& tk, int& val, const std::string& what, std::string& err) {
  long tmp = 0;
  if (!tk.readInt(tmp, what, err)) return false;
  if (tmp < std::numeric_limits<int>::min() || tmp > std::numeric_limits<int>::max()) {
    err = what + " out of range: " + std::to_string(tmp);
    return false;
  }
  val = static_cast<int>(tmp);
  return true;
}

bool readCount(Tokenizer& tk, long& count, const std::string& what, std::string& err) {
  if (!tk.readInt(count, what, err)) return false;
  if (count < 0) {
    err = "negative " + what;
    return false;
  }
  return true;
}

/// Read "KEYWORD <k> <var_1> <bound_1> <value_1> ..."
bool readChanged(Tokenizer& tk, const std::string& keyword, std::vector<int>& var, std::vector<int>& bound,
    std::vector<double>& value, const int num_cols, std::string& err) {
  long num = 0;
  if (!tk.expect(keyword, err) || !readCount(tk, num, keyword, err)) return false;
  // Counts read from the file are not trusted for allocation: containers grow as records are read
  for (long i = 0; i < num; i++) {
    long col = -1;
    int bd = 0;
    double val = 0.;
    if (!tk.readInt(col, "changed variable", err) || !readIntVal(tk, bd, "changed bound", err)
        || !tk.readDouble(val, "changed value", err)
        || !checkColumn(col, num_cols, keyword, err) || !checkBound(bd, keyword, err)) {
      return false;
    }
    var.push_back(static_cast<int>(col));
    bound.push_back(bd);
    value.push_back(val);
  }
  return true;
}

/// Read "KEYWORD <k>" followed by k "INEQ ..." records
bool readIneqs(Tokenizer& tk, const std::string& keyword, std::vector<OsiRowCut>& ineqs,
    const int num_cols, std::string& err) {
  long num = 0;
  if (!tk.expect(keyword, err) || !readCount(tk, num, keyword, err)) return false;
  std::vector<int> ind;
  std::vector<double> val;
  for (long ineq_ind = 0; ineq_ind < num; ineq_ind++) {
    double lb = 0., ub = 0.;
    long nnz = 0;
    if (!tk.expect("INEQ", err) || !tk.readDouble(lb, "lb", err) || !tk.readDouble(ub, "ub", err)
        || !readCount(tk, nnz, "number of nonzeros", err)) {
      return false;
    }
    if (nnz > num_cols) {
      err = "inequality with " + std::to_string(nnz) + " nonzeros";
      return false;
    }
    ind.clear();
    val.clear();
    for (long el = 0; el < nnz; el++) {
      long col = -1;
      double coeff = 0.;
      if (!tk.readInt(col, "column index", err) || !tk.readDouble(coeff, "coefficient", err)
          || !checkColumn(col, num_cols, "INEQ", err)) {
        return false;
      }
      ind.push_back(static_cast<int>(col));
      val.push_back(coeff);
    }
    OsiRowCut ineq;
    ineq.setRow(static_cast<int>(nnz), ind.data(), val.data(), false);
    ineq.setLb(lb);
    ineq.setUb(ub);
    ineqs.push_back(ineq);
  }
  return true;
}

/// Read "KEYWORD 0" or "KEYWORD 1 <num_structural> <num_artificial> S<...> A<...>"; \p ws is set only for a basis
bool readBasis(Tokenizer& tk, const std::string& keyword, CoinWarmStart*& ws, const int num_cols, std::string& err) {
  ws = NULL;
  bool has_basis = false;
  if (!tk.expect(keyword, err) || !readBool(tk, has_basis, keyword, err)) return false;
  if (!has_basis) return true;
  long num_struct = 0, num_artif = 0;
  std::string struct_tok, artif_tok;
  if (!readCount(tk, num_struct, "number of structurals", err)
      || !readCount(tk, num_artif, "number of artificials", err)
      || !tk.readString(struct_tok, "structural statuses", err)
      || !tk.readString(artif_tok, "artificial statuses", err)) {
    return false;
  }
  if (num_struct != num_cols) {
    err = keyword + " has " + std::to_string(num_struct) + " structurals, not " + std::to_string(num_cols);
    return false;
  }
  if (struct_tok.empty() || struct_tok[0] != 'S' || static_cast<long>(struct_tok.size()) != num_struct + 1
      || artif_tok.empty() || artif_tok[0] != 'A' || static_cast<long>(artif_tok.size()) != num_artif + 1) {
    err = keyword + ": status strings do not match the number of structurals and artificials";
    return false;
  }
  auto toStatus = [](const char c, CoinWarmStartBasis::Status& status) -> bool {
    for (int s = 0; s < 4; s++) {
      if (BASIS_STATUS_CHAR[s] == c) {
        status = static_cast<CoinWarmStartBasis::Status>(s);
        return true;
      }
    }
    return false;
  };
  // Sizes were checked against the tokens actually read, so allocating them is safe
  CoinWarmStartBasis* basis = new CoinWarmStartBasis();
  basis->setSize(static_cast<int>(num_struct), static_cast<int>(num_artif));
  CoinWarmStartBasis::Status status;
  for (long i = 0; i < num_struct; i++) {
    if (!toStatus(struct_tok[i + 1], status)) {
      delete basis;
      err = keyword + ": bad status character '" + std::string(1, struct_tok[i + 1]) + "'";
      return false;
    }
    basis->setStructStatus(static_cast<int>(i), status);
  }
  for (long i = 0; i < num_artif; i++) {
    if (!toStatus(artif_tok[i + 1], status)) {
      delete basis;
      err = keyword + ": bad status character '" + std::string(1, artif_tok[i + 1]) + "'";
      return false;
    }
    basis->setArtifStatus(static_cast<int>(i), status);
  }
  ws = basis;
  return true;
}

} // namespace

bool writeDisjunctionToFile(const std::string& filename, const DisjFileInfo& info,
    const Disjunction& disj, std::string& error_msg, const bool save_bases) {
  const int num_cols = info.num_cols;
  std::string text, line;
  auto addLine = [&text](const std::string& line) { text += line; text += '\n'; };

  line = "VPC_DISJ_FILE"; appendInt(line, DisjFileInfo::VERSION); addLine(line);
  addLine("INSTANCE " + escapeString(info.instance));
  line = "NUM_COLS"; appendInt(line, num_cols); addLine(line);
  addLine("NAME " + escapeString(disj.name));
  line = "ID"; appendInt(line, disj.id); addLine(line);
  line = "NUM_TERMS"; appendInt(line, disj.num_terms);
  line += " NUM_PRUNED_TERMS"; appendInt(line, disj.num_pruned_terms);
  line += " NUM_INFEASIBLE_TERMS"; appendInt(line, disj.num_infeasible_terms);
  line += " BUILT_AS_FULL_TREE"; appendInt(line, disj.built_as_full_tree ? 1 : 0);
  addLine(line);
  line = "BEST_OBJ"; appendDouble(line, disj.best_obj);
  line += " WORST_OBJ"; appendDouble(line, disj.worst_obj);
  line += " INTEGER_OBJ"; appendDouble(line, disj.integer_obj);
  line += " ROOT_OBJ"; appendDouble(line, disj.root_obj);
  addLine(line);
  line = "INTEGER_SOL"; appendInt(line, static_cast<long>(disj.integer_sol.size()));
  for (const double val : disj.integer_sol) appendDouble(line, val);
  addLine(line);
  line = "COMMON_CHANGED";
  if (!appendChanged(line, disj.common_changed_var, disj.common_changed_bound, disj.common_changed_value,
        num_cols, "common changed bounds", error_msg)) {
    return false;
  }
  addLine(line);
  line = "COMMON_INEQS"; appendInt(line, static_cast<long>(disj.common_ineqs.size())); addLine(line);
  if (!appendIneqs(text, disj.common_ineqs, num_cols, "common inequalities", error_msg)) return false;

  line = "NUM_TERM_RECORDS"; appendInt(line, static_cast<long>(disj.terms.size())); addLine(line);
  for (size_t term_ind = 0; term_ind < disj.terms.size(); term_ind++) {
    const DisjunctiveTerm& term = disj.terms[term_ind];
    const std::string where = "term " + std::to_string(term_ind);
    line = "TERM"; appendInt(line, static_cast<long>(term_ind));
    line += " TYPE " + escapeString(term.type);
    line += " NAME " + escapeString(term.name);
    line += " FEASIBLE"; appendInt(line, term.is_feasible ? 1 : 0);
    line += " OBJ"; appendDouble(line, term.obj);
    addLine(line);
    line = "CHANGED";
    if (!appendChanged(line, term.changed_var, term.changed_bound, term.changed_value, num_cols, where, error_msg)) {
      return false;
    }
    addLine(line);
    line = "INEQS"; appendInt(line, static_cast<long>(term.ineqs.size())); addLine(line);
    if (!appendIneqs(text, term.ineqs, num_cols, where, error_msg)) return false;
    line = "BASIS";
    if (!appendBasis(line, term.basis, save_bases, where, error_msg)) return false;
    addLine(line);
    line = "BASIS_EXTENDED";
    if (!appendBasis(line, term.basis_extended, save_bases, where, error_msg)) return false;
    addLine(line);
  }
  addLine("END");

  return TokenIO::writeTextFile(filename, text, error_msg);
} /* writeDisjunctionToFile */

bool readDisjunctionFromFile(const std::string& filename, DisjFileInfo& info,
    Disjunction& disj, std::string& error_msg) {
  std::string text;
  if (!TokenIO::readTextFile(filename, text, error_msg)) return false;

  Tokenizer tk(text);
  std::string err;
  long version = 0, num_cols = 0;
  if (!tk.readKeyInt("VPC_DISJ_FILE", version, err)) {
    error_msg = "\"" + filename + "\" is not a VPC disjunction file: " + err;
    return false;
  }
  if (version != DisjFileInfo::VERSION) {
    error_msg = "unsupported disjunction file version " + std::to_string(version)
      + " (expected " + std::to_string(DisjFileInfo::VERSION) + ")";
    return false;
  }
  DisjFileInfo new_info;
  std::string instance_tok;
  if (!tk.expect("INSTANCE", err) || !tk.readString(instance_tok, "INSTANCE", err)
      || !tk.readKeyInt("NUM_COLS", num_cols, err)) {
    error_msg = "bad header in \"" + filename + "\": " + err;
    return false;
  }
  if (num_cols < 0 || num_cols > std::numeric_limits<int>::max()) {
    error_msg = "bad header in \"" + filename + "\": NUM_COLS " + std::to_string(num_cols);
    return false;
  }
  // The instance name is an escaped string; a bare token (as in a cut file) is also accepted
  if (instance_tok[0] == '"') {
    if (!unescapeString(instance_tok, new_info.instance)) {
      error_msg = "bad header in \"" + filename + "\": bad string for INSTANCE: \"" + instance_tok + "\"";
      return false;
    }
  } else {
    new_info.instance = instance_tok;
  }
  new_info.num_cols = static_cast<int>(num_cols);
  const int ncols = new_info.num_cols;

  // Read into local copies so that disj is unchanged on failure
  std::string name;
  int id = -1;
  long num_terms = 0, num_pruned_terms = 0, num_infeasible_terms = 0;
  bool built_as_full_tree = false;
  double best_obj = 0., worst_obj = 0., integer_obj = 0., root_obj = 0.;
  std::vector<double> integer_sol;
  std::vector<int> common_var, common_bound;
  std::vector<double> common_value;
  std::vector<OsiRowCut> common_ineqs;
  long num_sol = 0;
  if (!tk.expect("NAME", err) || !readEscaped(tk, name, "NAME", err)
      || !tk.expect("ID", err) || !readIntVal(tk, id, "ID", err)
      || !tk.expect("NUM_TERMS", err) || !readCount(tk, num_terms, "NUM_TERMS", err)
      || !tk.expect("NUM_PRUNED_TERMS", err) || !readCount(tk, num_pruned_terms, "NUM_PRUNED_TERMS", err)
      || !tk.expect("NUM_INFEASIBLE_TERMS", err) || !readCount(tk, num_infeasible_terms, "NUM_INFEASIBLE_TERMS", err)
      || !tk.expect("BUILT_AS_FULL_TREE", err) || !readBool(tk, built_as_full_tree, "BUILT_AS_FULL_TREE", err)
      || !tk.readKeyDouble("BEST_OBJ", best_obj, err)
      || !tk.readKeyDouble("WORST_OBJ", worst_obj, err)
      || !tk.readKeyDouble("INTEGER_OBJ", integer_obj, err)
      || !tk.readKeyDouble("ROOT_OBJ", root_obj, err)
      || !tk.expect("INTEGER_SOL", err) || !readCount(tk, num_sol, "INTEGER_SOL", err)) {
    error_msg = "bad disjunction record in \"" + filename + "\": " + err;
    return false;
  }
  if (num_terms > std::numeric_limits<int>::max() || num_pruned_terms > std::numeric_limits<int>::max()
      || num_infeasible_terms > std::numeric_limits<int>::max()) {
    error_msg = "bad disjunction record in \"" + filename + "\": number of terms too large";
    return false;
  }
  for (long i = 0; i < num_sol; i++) {
    double val = 0.;
    if (!tk.readDouble(val, "INTEGER_SOL value", err)) {
      error_msg = "bad disjunction record in \"" + filename + "\": " + err;
      return false;
    }
    integer_sol.push_back(val);
  }
  if (!readChanged(tk, "COMMON_CHANGED", common_var, common_bound, common_value, ncols, err)
      || !readIneqs(tk, "COMMON_INEQS", common_ineqs, ncols, err)) {
    error_msg = "bad disjunction record in \"" + filename + "\": " + err;
    return false;
  }

  long num_records = 0;
  if (!tk.expect("NUM_TERM_RECORDS", err) || !readCount(tk, num_records, "NUM_TERM_RECORDS", err)) {
    error_msg = "bad disjunction record in \"" + filename + "\": " + err;
    return false;
  }
  std::vector<DisjunctiveTerm> terms;
  for (long term_ind = 0; term_ind < num_records; term_ind++) {
    terms.emplace_back();
    DisjunctiveTerm& term = terms.back();
    long file_term_ind = -1;
    if (!tk.readKeyInt("TERM", file_term_ind, err)
        || !tk.expect("TYPE", err) || !readEscaped(tk, term.type, "TYPE", err)
        || !tk.expect("NAME", err) || !readEscaped(tk, term.name, "NAME", err)
        || !tk.expect("FEASIBLE", err) || !readBool(tk, term.is_feasible, "FEASIBLE", err)
        || !tk.readKeyDouble("OBJ", term.obj, err)
        || !readChanged(tk, "CHANGED", term.changed_var, term.changed_bound, term.changed_value, ncols, err)
        || !readIneqs(tk, "INEQS", term.ineqs, ncols, err)
        || !readBasis(tk, "BASIS", term.basis, ncols, err)
        || !readBasis(tk, "BASIS_EXTENDED", term.basis_extended, ncols, err)) {
      error_msg = "bad record for term " + std::to_string(term_ind) + " in \"" + filename + "\": " + err;
      return false;
    }
    if (file_term_ind != term_ind) {
      error_msg = "bad record for term " + std::to_string(term_ind) + " in \"" + filename
        + "\": term index " + std::to_string(file_term_ind);
      return false;
    }
  }
  if (!tk.expect("END", err)) {
    error_msg = "bad end of \"" + filename + "\": " + err;
    return false;
  }
  std::string extra;
  if (tk.next(extra)) {
    error_msg = "bad end of \"" + filename + "\": unexpected \"" + extra + "\" after END";
    return false;
  }

  // Success: replace the fields of the Disjunction base class
  info = new_info;
  disj.name = name;
  disj.id = id;
  disj.num_terms = static_cast<int>(num_terms);
  disj.num_pruned_terms = static_cast<int>(num_pruned_terms);
  disj.num_infeasible_terms = static_cast<int>(num_infeasible_terms);
  disj.built_as_full_tree = built_as_full_tree;
  disj.best_obj = best_obj;
  disj.worst_obj = worst_obj;
  disj.integer_obj = integer_obj;
  disj.root_obj = root_obj;
  disj.integer_sol.swap(integer_sol);
  disj.common_changed_var.swap(common_var);
  disj.common_changed_bound.swap(common_bound);
  disj.common_changed_value.swap(common_value);
  disj.common_ineqs.swap(common_ineqs);
  disj.terms.swap(terms); // the old terms (and their bases) are freed with the local vector
  return true;
} /* readDisjunctionFromFile */
