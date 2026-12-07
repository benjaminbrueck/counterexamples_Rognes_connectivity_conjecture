// pc_perfect_facets.cpp -- perfect forms of a Hermitian T-space and the facet orbits of their perfect cones,
// computed by polyhedral_common's own perfect-form enumeration (no upstream file is modified).
//
// Usage:  pc_perfect_facets FILE.nml > OUT.txt
//   FILE.nml: a namelist with the blocks &DATA (arithmetic = "gmp") and &TSPACE (as for
//   PERF_SerialPerfectComputation, e.g. TypeTspace = "ImagQuad", RealImagDim = N, RealImagSum = S,
//   RealImagProd = P, ListComm = "Use_realimag", ...).  Unused keys of the other blocks are ignored.
//
// What is computed (library calls of the pinned polyhedral_common, all in the arithmetic chosen by
// `arithmetic`; "gmp" = mpq_class/mpz_class):
//   EnumerateAndStore_Serial with DataPerfectTspaceFunc (as in get_full_complex_enumeration_kernel,
//   src_perfect/perfect_complex.h): the inequivalent perfect forms (Voronoi's algorithm); for each form,
//   f_adj = TSPACE_GetAdjacencies (src_perfect/perfect_tspace.h) returns one record per orbit of facets of the
//   perfect cone under the stabiliser computed by SimplePerfect_Stabilizer; each record carries eInc = the facet as
//   an incidence vector on the duplicated shortest-vector list SHV_T = conversion_and_duplication(SHV)
//   (row 2i = v_i, row 2i+1 = -v_i).
//
// Output (plain text, one item per line, integers/rationals in decimal):
//   NCLASS n
//   then for each class i = 0..n-1:
//     CLASS i
//     GRPSIZE g                       (order of the stabiliser as a permutation group on SHV_T)
//     MIN m                           (minimum of the Gram matrix)
//     GRAM d                          then d lines of d rationals (real 2N x 2N Gram matrix)
//     SHV r d                         then r lines: the rows of SHV_T (d = 2N integers each)
//     NADJ a                          then a lines: "ADJ j k i_1 ... i_k" = facet orbit with neighbour class j
//                                     and the k row indices of SHV_T on the facet
//   END
// Vector layout (upstream ImagQuad convention): u = x + alpha*y with x = first N, y = last N coordinates,
// alpha^2 - S*alpha + P = 0.  Interpretation and exact re-verification of everything: perfect_library.py.
#include "NumberTheoryBoostCppInt.h"
#include "NumberTheoryBoostGmpInt.h"
#include "NumberTheory.h"
#include "perfect_complex.h"
#include "Permutation.h"
#include "Group.h"
#include "Arithmetic_dispatch_types.h"

template <typename T, typename Tint, typename Tgroup>
void run(FullNamelist const &eFull, std::ostream &os) {
  SingleBlock const &BlockTSPACE = eFull.get_block("TSPACE");
  LinSpaceMatrix<T> LinSpa = ReadTspace<T, Tint, Tgroup>(BlockTSPACE, os);
  using TintGroup = typename Tgroup::Tint;
  int n = LinSpa.n;
  int dimEXT = LinSpa.ListMat.size();
  PolyHeuristicSerial<TintGroup> AllArr = AllStandardHeuristicSerial<T, TintGroup>(dimEXT, os);
  RecordDualDescOperation<T, Tgroup> rddo(AllArr, os);
  DataPerfectTspace<T, Tint, Tgroup> data{LinSpa, OnlineHierarchicalMatrixReduction<Tint>(n, std::cerr),
                                         false, false, std::move(rddo)};
  using Tdata = DataPerfectTspaceFunc<T, Tint, Tgroup>;
  Tdata data_func{std::move(data)};
  using Tobj = typename Tdata::Tobj;
  using TadjO = typename Tdata::TadjO;
  using Tout = DatabaseEntry_Serial<Tobj, TadjO>;
  auto f_incorrect = [&]([[maybe_unused]] Tobj const &x) -> bool { return false; };
  std::optional<std::vector<Tout>> opt =
      EnumerateAndStore_Serial<Tdata, decltype(f_incorrect)>(data_func, f_incorrect, 0);
  if (!opt) {
    std::cerr << "pc_perfect_facets: enumeration returned no database\n";
    throw TerminalException{1};
  }
  std::vector<Tout> const &l_tot = *opt;
  std::ostream &out = std::cout;
  out << "NCLASS " << l_tot.size() << "\n";
  for (size_t i = 0; i < l_tot.size(); i++) {
    Tobj const &x = l_tot[i].x;
    MyMatrix<T> SHV_T = conversion_and_duplication<T, Tint>(x.tsp.rec_shv.SHV);
    out << "CLASS " << i << "\n";
    out << "GRPSIZE " << x.GRP.size() << "\n";
    out << "MIN " << x.tsp.rec_shv.min << "\n";
    out << "GRAM " << x.Gram.rows() << "\n";
    for (int a = 0; a < x.Gram.rows(); a++) {
      for (int b = 0; b < x.Gram.cols(); b++)
        out << (b ? " " : "") << x.Gram(a, b);
      out << "\n";
    }
    out << "SHV " << SHV_T.rows() << " " << SHV_T.cols() << "\n";
    for (int a = 0; a < SHV_T.rows(); a++) {
      for (int b = 0; b < SHV_T.cols(); b++)
        out << (b ? " " : "") << SHV_T(a, b);
      out << "\n";
    }
    out << "NADJ " << l_tot[i].ListAdj.size() << "\n";
    for (auto const &adj : l_tot[i].ListAdj) {
      Face const &f = adj.x.eInc;
      if (static_cast<int>(f.size()) != SHV_T.rows()) {
        std::cerr << "pc_perfect_facets: eInc length " << f.size() << " != |SHV_T| " << SHV_T.rows() << "\n";
        throw TerminalException{1};
      }
      out << "ADJ " << adj.iOrb << " " << f.count();
      for (size_t a = 0; a < f.size(); a++)
        if (f[a])
          out << " " << a;
      out << "\n";
    }
  }
  out << "END\n";
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  try {
    FullNamelist eFull = NAMELIST_GetStandard_ENUMERATE_PERFECT_COMPLEX_TSPACE();
    if (argc != 2) {
      std::cerr << "usage: pc_perfect_facets FILE.nml > OUT.txt\n";
      return 1;
    }
    NAMELIST_ReadNamelistFile(argv[1], eFull);
    std::string arithmetic = GetNamelistStringEntry(eFull, "DATA", "arithmetic");
    if (arithmetic != "gmp") {
      std::cerr << "pc_perfect_facets: only arithmetic = \"gmp\" is supported\n";
      return 1;
    }
    using Tgroup = permutalib::Group<permutalib::SingleSidedPerm<uint32_t>, mpz_class>;
    run<mpq_class, mpz_class, Tgroup>(eFull, std::cerr);
  } catch (TerminalException const &e) {
    std::cerr << "pc_perfect_facets: error\n";
    return e.eVal;
  }
  return 0;
}
