extern "C" {
#include <cs.h>
}

#include "MSOAlg.h"
#include <algorithm>
#include <cstdint>
#include <string>
#include <vector>
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/list.h>

namespace nb = nanobind;

static_assert(sizeof(csi) == sizeof(int64_t), "csi (CSparse index type) is expected to be 64-bit");

/// Input index array (indptr/indices of a scipy.sparse CSC matrix)
template <typename T> using IndexArray = nb::ndarray<const T, nb::ndim<1>, nb::c_contig, nb::device::cpu>;

/// Reads a 1D contiguous int32 or int64 array (scipy uses int64 for very large matrices).
/// No implicit conversion, so e.g. float arrays are rejected instead of silently truncated.
std::vector<csi>
read_index_array(const nb::handle &h, const char *name)
{
    IndexArray<int32_t> a32;
    if (nb::try_cast(h, a32, false)) {
        return {a32.data(), a32.data() + a32.shape(0)};
    }
    IndexArray<int64_t> a64;
    if (nb::try_cast(h, a64, false)) {
        return {a64.data(), a64.data() + a64.shape(0)};
    }
    throw nb::type_error((std::string("Expected ") + name + " to be a 1D contiguous int32 or int64 numpy array").c_str());
}

/// Output: 1D numpy array of int64
using IntVec = nb::ndarray<nb::numpy, int64_t, nb::ndim<1>>;

/// A CSC matrix in CSparse format whose arrays are owned by std::vectors (freed automatically).
struct CscMatrix {
    std::vector<csi> p;
    std::vector<csi> i;
    std::vector<double> x;
    cs mat{};
};

/// Converts a scipy.sparse CSC matrix object to a CSparse matrix.
/// Only the structure (indptr/indices) is used; all nonzero values are set to 1.0.
///
/// @param o The scipy.sparse.csc_matrix object to convert.
/// @return The converted CSC matrix.
CscMatrix
get_cs_matrix(const nb::object &o)
{
    auto shape = nb::cast<nb::tuple>(o.attr("shape"));
    auto m = nb::cast<csi>(shape[0]);
    auto n = nb::cast<csi>(shape[1]);
    auto nnz = nb::cast<csi>(o.attr("nnz"));

    CscMatrix sm;
    sm.p = read_index_array(o.attr("indptr"), "indptr");
    sm.i = read_index_array(o.attr("indices"), "indices");

    if (m < 0 || n < 0 || nnz < 0 || sm.p.size() != static_cast<size_t>(n + 1) ||
        sm.i.size() < static_cast<size_t>(nnz)) {
        throw nb::value_error("Inconsistent CSC matrix: unexpected length of indptr/indices");
    }
    sm.i.resize(nnz);
    sm.x.assign(nnz, 1.0);
    sm.mat = cs{.nzmax = nnz, .m = m, .n = n, .p = sm.p.data(), .i = sm.i.data(), .x = sm.x.data(), .nz = -1};
    return sm;
}

/// Copies n integers into a new numpy array that owns its data.
IntVec
to_numpy(const csi *src, size_t n)
{
    auto *buf = new int64_t[n];
    std::copy(src, src + n, buf);
    nb::capsule owner(buf, [](void *ptr) noexcept { delete[] static_cast<int64_t *>(ptr); });
    return IntVec(buf, {n}, owner);
}

/// @brief Compute the Dulmage-Mendelsohn permutation for a given sparse matrix.
/// @param o  - nanonbind python object representing the sparse matrix X.
/// @return p, q, r, s, cc, rr, m where
/// p and q are row and column permutation vectors, respectively, such that X(p, q) has a block upper triangular form. r
/// and s are index vectors indicating the block boundaries for the fine decomposition. cc and rr are vectors of length
/// five indicating the block boundaries of the coarse decomposition. m is the matching vector, m[i] = j if
/// equation i is matched to variable j, -1 otherwise.
nb::tuple
dmperm(const nb::object &o)
{
    const CscMatrix sm = get_cs_matrix(o);
    csd *dm = cs_dmperm(&sm.mat, 0);
    if (dm == nullptr) {
        throw std::runtime_error("cs_dmperm failed");
    }

    // Create matching vector: m[p[rr[k]:rr[k+1]]] = q[cc[k+1]:cc[k+2]] for k = 0, 1, 2
    std::vector<csi> data_m(sm.mat.m, -1);
    for (int k = 0; k < 3; k++) {
        for (csi i = 0; i < dm->rr[k + 1] - dm->rr[k]; i++) {
            data_m[dm->p[i + dm->rr[k]]] = dm->q[dm->cc[k + 1] + i];
        }
    }

    const auto m = static_cast<size_t>(sm.mat.m);
    const auto n = static_cast<size_t>(sm.mat.n);
    const auto nb_blocks = static_cast<size_t>(dm->nb + 1);
    auto result = nb::make_tuple(to_numpy(dm->p, m), to_numpy(dm->q, n), to_numpy(dm->r, nb_blocks),
                                 to_numpy(dm->s, nb_blocks), to_numpy(dm->cc, 5), to_numpy(dm->rr, 5),
                                 to_numpy(data_m.data(), m));
    cs_dfree(dm);
    return result;
}

/// @brief Compute the MSO (Minimally Structural Overdetermined) sets for a given sparse matrix.
/// @param o - nanonbind python object representing the sparse matrix.
MSOList
MSO(const nb::object &o)
{
    CscMatrix sm = get_cs_matrix(o);

    const StructuralAnalysisModel model(&sm.mat);
    MSOResult result;
    MSOAlg alg(model);
    alg.MSO(result);
    return result.msos;
}

NB_MODULE(dmpermlib, m)
{
    m.def("MSO", &MSO);
    m.def("dmperm", &dmperm);
}
