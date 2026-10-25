#define ARMA_64BIT_WORD 1
#include <RcppArmadillo.h>
#include <RcppParallel.h>
#include <RcppThread.h>
#include <cmath>
#include <cstdlib>
#include <tuple>
using namespace Rcpp;
using namespace arma;
using namespace RcppParallel;
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::depends(RcppParallel)]]
// [[Rcpp::plugins(cpp11)]]
// [[Rcpp::depends(RcppThread)]]

// POD result containers used to escape the R API from inside parallel regions.
// All fields are pure C++ (arma uses standard new/malloc, not the R allocator),
// so these structs are safe to construct and copy on worker threads.
struct AlgoResult {
    arma::mat alpha_hat;
    unsigned int K_hat;
    arma::uvec groups_hat; // stored as column vec; transpose at R-translation
    unsigned int iter;
    bool convergence_ind;
    arma::vec edf; // group-wise effective degrees of freedom; empty unless a smoothness penalty is used
    arma::vec edf_ind; // individual smoother contributions, one per unit
    arma::vec theta_hat; // global coefficients; empty unless global regressors are supplied
    double edf_global = arma::datum::nan; // dof the global block adds net of the group smoothers
    arma::mat psi_hat; // individual coefficients, q_ind x N; empty unless ind regressors are supplied
};
struct ICResult {
    double IC;
    arma::vec fitted;
    arma::vec resid;
    double msr;
};
// Cached Gram matrices for the global-coefficient block. Built once in
// fuse_time_routine and read-only afterwards, so the parallel lambda workers can hold
// it by const reference. Empty (active == false) when no global regressors are given,
// in which case every global branch is skipped and the legacy path runs unchanged.
struct GlobalCache {
    bool active = false;
    unsigned int q_star = 0;
    arma::mat Q_tilde;             // NT x q*
    std::vector<arma::uvec> rows;  // source-order unit rows, computed once
    std::vector<arma::mat> ZtZ_i;  // p* x p*, ind-CORRECTED when an ind block is active
    // The same Gram BEFORE the individual correction. Populated only when an individual
    // block is present, and only so the identification guard can ask whether the
    // correction ADDED a null direction -- the grouped block is routinely rank deficient
    // on its own (a clamped B-spline basis is a partition of unity, so a grouped
    // time-varying intercept is singular in the 1_J direction with or without `ind_coef`)
    std::vector<arma::mat> ZtZ_raw_i;
    std::vector<arma::mat> G_i;    // p* x q*, = Z~_i'Q~_i
    std::vector<arma::vec> Zty_i;  // p*
    arma::mat QtQ;                 // q* x q*
    arma::vec Qty;                 // q*
    arma::vec Q_raw_norm;          // column norms of Q BEFORE the within transform
    arma::mat P_Q;                 // q* x q*, empty when unpenalized
    arma::mat A_admm;              // pinv(Q~'Q~ + N*P_Q)
    arma::mat contrasts;           // complement of accepted constant-level gauges; empty if none
};

// Invert only identified coordinates; a full-size projected pinv can invert roundoff
// along a known null direction again.
arma::mat globalInverse(const GlobalCache &gc, const arma::mat &S)
{
    if (gc.contrasts.is_empty()) return arma::pinv(arma::symmatu(S));
    const arma::mat &C = gc.contrasts;
    return C * arma::pinv(arma::symmatu(C.t() * S * C)) * C.t();
}

// Cached Gram matrices for the individual-coefficient block. One psi_i per unit, so every
// object here is indexed by i and the block is block diagonal by construction -- the exact
// opposite of GlobalCache, where one theta couples every unit. Built once, read-only
// afterwards, and unlike the global Schur it does NOT depend on the grouping, so it is never
// rebuilt inside the candidate-grouping loop.
//
// The curvature penalty enters ONCE per unit in BOTH stages: psi_i is a singleton group, so
// unlike the grouped block (N times, then once per group) and the global block (N*P_Q, then
// P_Q) there is nothing to fuse and nothing to rescale. That stage invariance is what lets a
// single A_i serve the ADMM and the post-Lasso stage alike.
struct IndCache {
    bool active = false;
    unsigned int q_ind = 0;
    arma::mat W_tilde;               // NT x q_ind, only to assemble fitted values and residuals
    std::vector<arma::mat> A_i;      // q_ind x q_ind, = pinv(W~_i'W~_i + P_W)
    std::vector<arma::mat> WtW_i;    // q_ind x q_ind, UNPENALIZED; identification and the jackknife
    std::vector<arma::mat> WtZ_i;    // q_ind x p*
    std::vector<arma::mat> WtQ_i;    // q_ind x q*, q_ind x 0 when there is no global block
    std::vector<arma::vec> Wty_i;    // q_ind
    arma::mat P_W;                   // q_ind x q_ind, empty when unpenalized
    // Column norms of W BEFORE the within transform, PER UNIT. Panel-wide norms would not
    // do: a regressor can be constant within one unit and vary in every other, and the
    // zero-column test has to be meaningful for that one unit on its own.
    std::vector<arma::vec> W_raw_norm_i;
};

// Row indices of each unit. Both caches must index identically, so this runs once and both
// consume the result; recomputing find() per cache invites the two to drift apart.
std::vector<arma::uvec> unitRows(const arma::uvec &i_index, const unsigned int &N)
{
    std::vector<std::vector<arma::uword>> buckets(N);
    for (arma::uword r = 0; r < i_index.n_elem; ++r)
    {
        const arma::uword id = i_index[r];
        if (id >= 1 && id <= N) buckets[id - 1].push_back(r);
    }
    std::vector<arma::uvec> rows(N);
    for (unsigned int i = 0; i < N; ++i)
    {
        rows[i].set_size(buckets[i].size());
        std::copy(buckets[i].begin(), buckets[i].end(), rows[i].begin());
    }
    return rows;
}

// Result of the split-panel jackknife applied to all blocks jointly.
struct SpjGlobalResult
{
    arma::mat alpha;
    arma::vec theta;
    arma::mat psi; // q_ind x N; empty when there is no individual block
};

// Forward declarations for the global-block helpers. The static routines (pagfl_algo,
// pagfl_routine) are defined above them in this file but call into them, so the prototypes
// live here. Default arguments are given ONCE, here, and omitted from the definitions.
IndCache buildIndCache(const arma::mat &Z_tilde, const arma::mat &Q_tilde,
                       const arma::mat &W_tilde, const arma::vec &y_tilde,
                       const arma::mat &W_raw, const unsigned int &N,
                       const std::vector<arma::uvec> &rows, const arma::mat &P_W);
void checkIndIdentification(const GlobalCache &gc, const IndCache &ic,
                            const std::vector<arma::uword> &T_i, const arma::uvec &groups,
                            const unsigned int &p_star, const unsigned int &J,
                            const unsigned int &p_ind_tv,
                            const Rcpp::CharacterVector &ind_names,
                            const Rcpp::CharacterVector &i_labels,
                            const bool &groups_final, const bool &verbose);
GlobalCache buildGlobalCache(const arma::mat &Z_tilde, const arma::mat &Q_tilde,
                             const arma::vec &y_tilde, const arma::mat &Q_raw,
                             const unsigned int &N, const std::vector<arma::uvec> &rows,
                             const arma::mat &P_Q, const IndCache &ic,
                             std::vector<arma::uword> &T_i_out);
// psi_i = A_i (W~_i'y~_i - W~_i'Z~_i alpha_{g(i)} - W~_i'Q~_i theta), assembled from the cache
// so the raw W~_i is never needed. Empty when the individual block is inactive.
arma::mat recoverPsi(const IndCache &ic, const GlobalCache &gc, const arma::mat &alpha,
                     const arma::uvec &groups, const arma::vec &theta, const unsigned int &N);
arma::vec prelimGlobal(const GlobalCache &gc, const arma::mat &penalty_mat,
                       const unsigned int &N, const unsigned int &p_star,
                       arma::vec *theta_out = nullptr);
// S_0 = Q~'Q~ - sum_k Gbar_k' pinv(ZZ_k) Gbar_k == Q~' M_Zbar Q~, UNPENALIZED. The ridge
// would otherwise rescue a genuinely unidentified direction and pinv would return min-norm
// garbage presented as an estimate. `groups` selects the partition the estimator actually
// solves over; regspace(1, N) gives the unit-wise case.
arma::mat globalSchur(const GlobalCache &gc, const arma::uvec &groups, const unsigned int &p_star)
{
    const unsigned int K = arma::max(groups);
    std::vector<arma::mat> ZZk(K, arma::mat(p_star, p_star, arma::fill::zeros));
    std::vector<arma::mat> Gbar(K, arma::mat(p_star, gc.q_star, arma::fill::zeros));
    for (arma::uword i = 0; i < groups.n_elem; i++)
    {
        const arma::uword k = groups(i) - 1;
        ZZk[k] += gc.ZtZ_i[i];
        Gbar[k] += gc.G_i[i];
    }
    arma::mat S0 = gc.QtQ;
    for (unsigned int k = 0; k < K; k++)
    {
        S0 -= Gbar[k].t() * arma::pinv(ZZk[k]) * Gbar[k];
    }
    return arma::symmatu(S0);
}

// Degrees-of-freedom surplus of Sec. 8.2: sum_k max(sum_{i in G_k} (T_i - 1 - q_ind) - p*, 0).
// The -1 and the -q_ind are per UNIT, because the fixed effects and the individual
// coefficients both stay per unit; the -p* is per GROUP.
double globalSurplus(const std::vector<arma::uword> &T_i, const arma::uvec &groups,
                     const unsigned int &p_star, const unsigned int &q_ind = 0)
{
    const unsigned int K = arma::max(groups);
    arma::vec rows_k(K, arma::fill::zeros);
    for (arma::uword i = 0; i < groups.n_elem; i++)
    {
        const arma::uword k = groups(i) - 1;
        rows_k(k) += static_cast<double>(T_i[i]) - 1.0 - static_cast<double>(q_ind);
    }
    double surplus = 0.0;
    for (unsigned int k = 0; k < K; k++)
    {
        surplus += std::max(rows_k(k) - static_cast<double>(p_star), 0.0);
    }
    return surplus;
}

void checkGlobalIdentification(GlobalCache &gc, const std::vector<arma::uword> &T_i,
                               const arma::uvec &groups, const unsigned int &p_star,
                               const unsigned int &J, const unsigned int &p_global_tv,
                               const unsigned int &q_ind, const bool &verbose);
arma::mat getAlphaGlobal(const arma::mat &X, const arma::vec &y, const unsigned int &N,
                         arma::uvec &i_index, const unsigned int &p,
                         const arma::uvec &groups_hat, const bool robust,
                         const bool &parallel, const arma::mat &penalty,
                         const GlobalCache &gc, const IndCache &ic, arma::vec &theta_out,
                         arma::mat *psi_out = nullptr,
                         arma::vec *edf_out = nullptr, double *edf_global_out = nullptr,
                         arma::vec *edf_ind_out = nullptr);
arma::uvec mergeTrivialGroupsGlobal(arma::uvec &groups_hat, const arma::vec &y,
                                    const arma::mat &X, const float &min_group_frac,
                                    const unsigned int &N, arma::uvec &i_index,
                                    const unsigned int &p, const bool robust,
                                    const bool &parallel, const arma::mat &penalty,
                                    const GlobalCache &gc, const IndCache &ic);
ICResult ICGlobal(const unsigned int &K, const arma::mat &alpha_hat, const arma::uvec &groups,
                  arma::vec &y_tilde, arma::mat &X_tilde, const double &rho,
                  const unsigned int &N, const GlobalCache &gc, const arma::vec &theta,
                  const IndCache &ic, const arma::mat &psi, const bool &fit_log = true,
                  const bool materialize = true);
SpjGlobalResult spjCorrecGlobal(const arma::mat &alpha_full, const arma::vec &theta_full,
                                const arma::mat &psi_full,
                                arma::mat &X, arma::vec &y, const arma::mat &Q_raw,
                                const arma::mat &W_raw,
                                const unsigned int &N, arma::uvec &i_index,
                                const unsigned int &p, const arma::uvec &groups_hat,
                                const bool &parallel, const unsigned int &q_star,
                                const unsigned int &q_ind,
                                const bool &P_Q_empty, const bool &P_W_empty);
bool spjGlobalFeasible(const arma::mat &Q_raw, const arma::mat &W_raw, arma::mat &X, arma::vec &y,
                       const unsigned int &N, arma::uvec &i_index, const unsigned int &p,
                       const GlobalCache &gc_full, const IndCache &ic_full,
                       const arma::uvec &groups, const bool &verbose);

arma::vec bspline_basis(arma::vec &x, const arma::vec &knot_vec, const unsigned int &d, const unsigned int &indx)
{
    arma::vec B_i;
    arma::vec zero_vec = arma::zeros<arma::vec>(x.n_elem);
    if (d == 0)
    {
        // Edge case, i.e. either ones or zeros
        B_i = zero_vec;
        arma::uvec indx_vec = arma::find((x >= knot_vec[indx]) && (x < knot_vec[indx + 1]));
        B_i.elem(indx_vec).fill(1);
    }
    else
    {
        // Convex combinations of the two lower degree basis functions
        arma::vec term_1 = (knot_vec[d + indx] - knot_vec[indx]) == 0 ? zero_vec : (x - knot_vec[indx]) / (knot_vec[d + indx] - knot_vec[indx]);
        arma::vec term_2 = (knot_vec[d + indx + 1] - knot_vec[indx + 1]) == 0 ? zero_vec : (knot_vec[indx + d + 1] - x) / (knot_vec[indx + d + 1] - knot_vec[indx + 1]);
        // Recursive definition of the final basis
        arma::vec lower_term_1 = bspline_basis(x, knot_vec, (d - 1), indx);
        arma::vec lower_term_2 = bspline_basis(x, knot_vec, (d - 1), indx + 1);
        B_i = term_1 % lower_term_1 + term_2 % lower_term_2;
    }
    return B_i;
}

// [[Rcpp::export]]
arma::mat bspline_system(arma::vec &x, const unsigned int &d, const arma::vec &knots, bool intercept)
{
    // Define the complete vector of boundary and interior knots
    unsigned int n = knots.n_elem;
    arma::vec boundary_knots = {knots[0], knots[n - 1]};
    arma::vec interior_knots = knots.subvec(1, n - 2);
    arma::vec knot_vec = arma::join_cols(arma::join_cols(arma::ones<arma::vec>(d + 1) * boundary_knots[0], interior_knots), arma::ones<arma::vec>(d + 1) * boundary_knots[1]);
    // Initialize the B-spline system
    unsigned int M = interior_knots.n_elem + d + 1;
    arma::mat B(x.n_elem, M, arma::fill::zeros);
    // Compute the B-spline basis
    for (unsigned int l = 0; l < M; l++)
    {
        B.col(l) = bspline_basis(x, knot_vec, d, l);
    }
    // Fix edge cases
    arma::uvec boundary_indices = arma::find(x == boundary_knots[1]);
    if (boundary_indices.n_elem > 0)
    {
        for (unsigned int i = 0; i < boundary_indices.n_elem; i++)
        {
            B(boundary_indices[i], M - 1) = 1;
        }
    }
    // Remove the intercept if required
    if (!intercept)
    {
        B.shed_col(0);
    }
    return B;
}

// Project the regressors on the spline bases
arma::mat buildZ(const arma::mat &X, const arma::mat &B, const arma::uvec &t_index, const unsigned int &p)
{
    if (p != X.n_cols || t_index.n_elem > X.n_rows)
        Rcpp::stop("Spline design dimensions do not match");
    for (arma::uword i = 0; i < t_index.n_elem; ++i)
        if (t_index[i] < 1 || t_index[i] > B.n_rows)
            Rcpp::stop("Spline time index is out of range");
    arma::mat Z(X.n_rows, B.n_cols * p, arma::fill::zeros);
    for (arma::uword j = 0; j < p; ++j)
        for (arma::uword k = 0; k < B.n_cols; ++k)
        {
            double *col = Z.colptr(j * B.n_cols + k);
            for (arma::uword i = 0; i < t_index.n_elem; ++i)
                col[i] = X(i, j) * B(t_index[i] - 1, k);
        }
    return Z;
}

// Ols via inverse chol decomposition
arma::vec ols_chol(arma::mat &XtX, arma::vec &Xty)
{
    // XtX = U^T U with U upper-triangular. Solve U^T z = Xty, then U beta = z.
    arma::mat chol_decomp = arma::chol(XtX);
    arma::vec z = arma::solve(arma::trimatl(chol_decomp.t()), Xty, arma::solve_opts::fast);
    arma::vec estim = arma::solve(arma::trimatu(chol_decomp), z, arma::solve_opts::fast);
    return estim;
}

arma::vec ols_naive(arma::mat &XtX, arma::vec &Xty)
{
    // pinv is load-bearing on the `robust = TRUE` path: it tolerates
    // rank-deficient designs (multicollinear regressors, unbalanced panels
    // where some Z_i'Z_i is rank-deficient) via SVD truncation of small
    // singular values. arma::solve — even with solve_opts::no_approx —
    // succeeds on ill-conditioned-but-not-quite-singular matrices and returns
    // a numerically very different answer, which breaks unbalanced-panel
    // tests by shifting group assignments. Keep pinv.
    return arma::pinv(XtX) * Xty;
}

// Delete one observation per individual unit of the index vector
arma::uvec deleteOneObsperI(const arma::uvec &vec)
{
    arma::uvec unique_i = arma::unique(vec);
    arma::uvec result(vec.n_elem - unique_i.n_elem);
    std::map<arma::uword, bool> seen;
    arma::uword pos = 0;
    for (arma::uword r = 0; r < vec.n_elem; ++r)
    {
        if (seen.emplace(vec[r], true).second) continue;
        result[pos++] = vec[r];
    }
    return result;
}

// Add one observation per individual unit to the index vector
arma::uvec addOneObsperI(const arma::uvec &vec)
{
    arma::uvec unique_values = arma::unique(vec);
    arma::uvec result = vec;
    arma::uvec indices;
    for (unsigned int i = 0; i < unique_values.n_elem; ++i)
    {
        indices = {unique_values[i]};
        result.insert_rows(result.n_elem, indices);
    }
    return arma::sort(result);
}

// Demean a matrix per individual
arma::mat demeanIndMat(const arma::mat &x, unsigned int N, const arma::uvec &i_index)
{
    arma::mat x_tilde = x;
    const auto rows = unitRows(i_index, N);
    arma::uvec ind_seq;
    arma::mat x_red;
    arma::rowvec means;

    for (unsigned int i = 0; i < N; i++)
    {
        ind_seq = rows[i];
        x_red = x.rows(ind_seq);
        means = arma::mean(x_red, 0);
        x_tilde.rows(ind_seq) = x_red - arma::repmat(means, x_red.n_rows, 1);
    }
    return x_tilde;
}

// Demean a vector per individual
// [[Rcpp::export]]
arma::vec demeanIndVec(const arma::vec &x, unsigned int N, const arma::uvec &i_index)
{
    arma::vec x_tilde = x;
    const auto rows = unitRows(i_index, N);
    arma::uvec ind_seq, finite_inds;
    arma::vec x_red;
    for (unsigned int i = 0; i < N; i++)
    {
        ind_seq = rows[i];
        x_red = x.elem(ind_seq);
        finite_inds = arma::find_finite(x_red);
        if (!finite_inds.is_empty())
        {
            x_tilde.elem(ind_seq) = x_red - arma::mean(x_red.elem(finite_inds));
        }
    }
    return x_tilde;
}

// Take column-wise differences of a matrix per individual
arma::mat fdIndMat(const arma::mat &x, unsigned int N, const arma::uvec &i_index)
{
    arma::mat x_tilde;
    const auto rows = unitRows(i_index, N);
    arma::uvec ind_seq;
    arma::mat x_red, delta;
    for (unsigned int i = 0; i < N; i++)
    {
        ind_seq = rows[i];
        x_red = x.rows(ind_seq);
        delta = arma::diff(x_red);
        x_tilde = arma::join_vert(x_tilde, delta);
    }
    return x_tilde;
}

// Take column-wise differences of a vector per individual
arma::vec fdIndVec(const arma::vec &x, unsigned int N, const arma::uvec &i_index)
{
    arma::mat x_tilde;
    const auto rows = unitRows(i_index, N);
    arma::uvec ind_seq;
    arma::vec x_red, delta;
    for (unsigned int i = 0; i < N; i++)
    {
        ind_seq = rows[i];
        x_red = x.rows(ind_seq);
        delta = arma::diff(x_red);
        x_tilde = arma::join_vert(x_tilde, delta);
    }
    return x_tilde;
}

// Pair blocks follow lexicographic i < j order.
arma::vec pairDifferences(const arma::vec &beta, const unsigned int N, const unsigned int p)
{
    arma::vec out(static_cast<arma::uword>(N) * (N - 1) * p / 2);
    arma::uword pair = 0;
    for (unsigned int i = 0; i < N; ++i)
        for (unsigned int j = i + 1; j < N; ++j, ++pair)
            out.subvec(pair * p, (pair + 1) * p - 1) =
                beta.subvec(static_cast<arma::uword>(i) * p, (static_cast<arma::uword>(i) + 1) * p - 1) -
                beta.subvec(static_cast<arma::uword>(j) * p, (static_cast<arma::uword>(j) + 1) * p - 1);
    return out;
}

arma::vec pairTransposeScaled(const arma::vec &values, const unsigned int N,
                              const unsigned int p, const double varrho)
{
    arma::vec out(static_cast<arma::uword>(N) * p, arma::fill::zeros);
    arma::uword pair = 0;
    for (unsigned int i = 0; i < N; ++i)
        for (unsigned int j = i + 1; j < N; ++j, ++pair)
        {
            const arma::uword i0 = static_cast<arma::uword>(i) * p;
            const arma::uword j0 = static_cast<arma::uword>(j) * p;
            for (unsigned int r = 0; r < p; ++r)
            {
                const double scaled = varrho * values(pair * p + r);
                out(i0 + r) += scaled;
                out(j0 + r) -= scaled;
            }
        }
    return out;
}

void addPairLaplacian(arma::mat &system, const unsigned int N,
                      const unsigned int p, const double varrho)
{
    const double diagonal = varrho * (N - 1);
    for (unsigned int i = 0; i < N; ++i)
    {
        const arma::uword i0 = static_cast<arma::uword>(i) * p;
        for (unsigned int r = 0; r < p; ++r)
            system(i0 + r, i0 + r) += diagonal;
        for (unsigned int j = i + 1; j < N; ++j)
        {
            const arma::uword j0 = static_cast<arma::uword>(j) * p;
            for (unsigned int r = 0; r < p; ++r)
            {
                system(i0 + r, j0 + r) -= varrho;
                system(j0 + r, i0 + r) -= varrho;
            }
        }
    }
}

// Obtain adaptive penalty weights
arma::vec getOmega(const arma::vec &delta, const double &kappa, const unsigned int &N, const unsigned int &p)
{
    const arma::uword n_pairs = static_cast<arma::uword>(N) * (N - 1) / 2;
    arma::vec omega(n_pairs);
    for (arma::uword i = 0; i < n_pairs; ++i)
    {
        const arma::uword start = i * p;
        // Float cast preserves the original code's precision behavior
        float norm_val = arma::norm(delta.subvec(start, start + p - 1), "fro");
        // Floor at the smallest normal float: numerically identical preliminary
        // estimates (possible under a heavy smoothness penalty) would otherwise
        // give an Inf weight (and NaN once multiplied by lambda = 0)
        norm_val = std::max(norm_val, std::numeric_limits<float>::min());
        omega(i) = std::pow(norm_val, -kappa);
    }
    return omega;
}

// Update the slope parameter vector
arma::vec getBeta(const arma::vec &invXovY, const arma::mat &invXov, const double &varrho,
                  const arma::vec &v, const arma::vec &delta, const unsigned int N, const unsigned int p)
{
    // See Mehrabani (2023, sec 5.1 step 2a/ 5.2 step 2a)
    arma::vec lagr_vev = pairTransposeScaled(delta - v / varrho, N, p, varrho);
    arma::vec beta = invXovY + invXov * lagr_vev;
    return beta;
}

// Apply the soft thresholding operator to one contiguous pair block.
void softThresholdPair(const arma::vec &xi, const arma::vec &weights,
                       arma::vec &delta, const arma::uword pair, const arma::uword p)
{
    const arma::uword start = pair * p;
    double c = 1 - weights(pair) / arma::norm(xi.subvec(start, start + p - 1), "fro");
    if (c < 0) c = 0; // NaN remains NaN, as in the old clamp.
    delta.subvec(start, start + p - 1) = c * xi.subvec(start, start + p - 1);
}

struct DeltaWorker : public Worker
{
    const arma::vec &xi;
    const arma::vec &ada_weights;
    arma::vec &delta;
    arma::uword p;

    DeltaWorker(const arma::vec &xi, const arma::vec &ada_weights, arma::vec &delta, arma::uword p)
        : xi(xi), ada_weights(ada_weights), delta(delta), p(p) {}

    void operator()(std::size_t begin, std::size_t end)
    {
        for (std::size_t i = begin; i < end; i++)
        {
            softThresholdPair(xi, ada_weights, delta, i, p);
        }
    }
};

// Update the parameter difference vector (see Mehrabani (2023, sec 5.1 step 2b))
arma::vec getDelta(const arma::vec &ada_weights, const arma::vec &beta, const arma::vec &v, const double &varrho, const unsigned int &N, const unsigned int &p, const bool &parallel)
{
    // Sum of parameter differences and the Lagrangian parameters
    arma::vec xi = pairDifferences(beta, N, p) + v / varrho;
    const arma::uword n_pairs = static_cast<arma::uword>(N) * (N - 1) / 2;
    arma::vec delta(n_pairs * p);
    // Vector of complete fusion parameter differences. Serial fallback when the
    // iteration count is small enough that thread dispatch overhead dominates.
    bool use_parallel = parallel && n_pairs >= 512;
    if (use_parallel)
    {
        const char *threads = std::getenv("RCPP_PARALLEL_NUM_THREADS");
        use_parallel = !(threads != nullptr && std::atoi(threads) == 1);
    }
    if (use_parallel)
    {
        DeltaWorker deltaWorker(xi, ada_weights, delta, p);
        parallelFor(0, n_pairs, deltaWorker);
    }
    else
    {
        for (arma::uword i = 0; i < n_pairs; i++)
        {
            softThresholdPair(xi, ada_weights, delta, i, p);
        }
    }
    return delta;
}

// Constructs  a block diagonal matrix from a vector of matrices
arma::sp_mat buildBlockDiag(const std::vector<arma::mat> &XList)
{
    arma::uword total_rows = 0;
    arma::uword total_cols = 0;
    arma::uword n_nonzero = 0;
    for (const auto &X : XList)
    {
        total_rows += X.n_rows;
        total_cols += X.n_cols;
        for (arma::uword j = 0; j < X.n_cols; ++j)
            for (arma::uword i = 0; i < X.n_rows; ++i)
                n_nonzero += (X(i, j) != 0.0);
    }

    if (n_nonzero == 0) return arma::sp_mat(total_rows, total_cols);
    arma::umat locations(2, n_nonzero);
    arma::vec values(n_nonzero);
    arma::uword row_start = 0;
    arma::uword col_start = 0;
    arma::uword k = 0;
    for (const auto &X : XList)
    {
        for (arma::uword j = 0; j < X.n_cols; ++j)
            for (arma::uword i = 0; i < X.n_rows; ++i)
                if (X(i, j) != 0.0)
                {
                    locations(0, k) = row_start + i;
                    locations(1, k) = col_start + j;
                    values(k++) = X(i, j);
                }
        row_start += X.n_rows;
        col_start += X.n_cols;
    }
    return arma::sp_mat(locations, values, total_rows, total_cols, true, true);
}

// Constructs a NT x Kp block predictor matrix
arma::sp_mat buildDiagX_block(const arma::mat &X, const unsigned int &N, arma::uvec &i_index, const arma::uvec &groups)
{
    // Construct a vector with one element per cross-sectional individual
    const auto rows = unitRows(i_index, N);
    std::vector<arma::mat> XMat_vec(N);
    arma::uvec ind_seq;
    for (unsigned int i = 0; i < N; i++)
    {
        ind_seq = rows[i];
        XMat_vec[i] = X.rows(ind_seq);
    }
    // Impose a certain grouping
    unsigned int nGroups = arma::max(groups);
    std::vector<arma::mat> XMat_tilde_vec(nGroups);
    for (unsigned int i = 0; i < nGroups; i++)
    {
        arma::mat groupMatrix;
        for (unsigned int j = 0; j < N; j++)
        {
            if (groups[j] == i + 1)
            {
                groupMatrix = arma::join_cols(groupMatrix, XMat_vec[j]);
            }
        }
        XMat_tilde_vec[i] = groupMatrix;
    }
    // Create the final block matrix
    arma::sp_mat X_tilde = buildBlockDiag(XMat_tilde_vec);
    return X_tilde;
}

// [[Rcpp::export]]
arma::mat buildDiagX_block_dense(const arma::mat &X, const unsigned int &N, arma::uvec &i_index, const arma::uvec &groups)
{
    // Construct a vector with one element per cross-sectional individual
    const auto rows = unitRows(i_index, N);
    std::vector<arma::mat> XMat_vec(N);
    arma::uvec ind_seq;
    for (unsigned int i = 0; i < N; i++)
    {
        ind_seq = rows[i];
        XMat_vec[i] = X.rows(ind_seq);
    }
    // Impose a certain grouping
    unsigned int nGroups = arma::max(groups);
    std::vector<arma::mat> XMat_tilde_vec(nGroups);
    for (unsigned int i = 0; i < nGroups; i++)
    {
        arma::mat groupMatrix;
        for (unsigned int j = 0; j < N; j++)
        {
            if (groups[j] == i + 1)
            {
                groupMatrix = arma::join_cols(groupMatrix, XMat_vec[j]);
            }
        }
        XMat_tilde_vec[i] = groupMatrix;
    }
    // Create the final block matrix
    arma::mat X_tilde = arma::mat(buildBlockDiag(XMat_tilde_vec));
    return X_tilde;
}

struct BetaWorker : public Worker
{
    const std::vector<arma::mat> &XMat_vec;
    const std::vector<arma::vec> &y_vec;
    const std::vector<std::vector<unsigned int>> &group_members;
    const std::vector<arma::uword> &group_size;
    const arma::uword X_ncols;
    const bool &robust;
    arma::mat &beta_mat;
    std::vector<arma::mat> &XMat_tilde_vec;
    std::vector<arma::mat> &XtX_tilde_vec;

    BetaWorker(const std::vector<arma::mat> &XMat_vec, const std::vector<arma::vec> &y_vec, const std::vector<std::vector<unsigned int>> &group_members, const std::vector<arma::uword> &group_size, const arma::uword X_ncols, const bool &robust, arma::mat &beta_mat, std::vector<arma::mat> &XMat_tilde_vec, std::vector<arma::mat> &XtX_tilde_vec)
        : XMat_vec(XMat_vec), y_vec(y_vec), group_members(group_members), group_size(group_size), X_ncols(X_ncols), robust(robust), beta_mat(beta_mat), XMat_tilde_vec(XMat_tilde_vec), XtX_tilde_vec(XtX_tilde_vec) {}

    void operator()(std::size_t begin, std::size_t end)
    {
        for (unsigned int i = begin; i < end; i++)
        {
            const std::vector<unsigned int> &members = group_members[i];
            arma::mat groupMatrix(group_size[i], X_ncols);
            arma::vec group_y(group_size[i]);
            arma::uword row_start = 0;
            for (unsigned int j : members)
            {
                const arma::uword rs = XMat_vec[j].n_rows;
                groupMatrix.rows(row_start, row_start + rs - 1) = XMat_vec[j];
                group_y.subvec(row_start, row_start + rs - 1) = y_vec[j];
                row_start += rs;
            }
            arma::mat Xt_tilde = groupMatrix.t();
            arma::mat XtX_tilde = Xt_tilde * groupMatrix;
            XMat_tilde_vec[i] = groupMatrix;
            XtX_tilde_vec[i] = XtX_tilde;
            arma::vec Xty_tilde = Xt_tilde * group_y;
            arma::vec beta;
            if (robust)
            {
                beta = ols_naive(XtX_tilde, Xty_tilde);
            }
            else
            {
                beta = ols_chol(XtX_tilde, Xty_tilde);
            }
            beta_mat.row(i) = beta.t();
        }
    }
};

// Constructs a NT x Kp block predictor matrix, inverse and cross-product
std::tuple<arma::sp_mat, arma::sp_mat, arma::vec> buildDiagX(const arma::mat &X, const arma::vec &y, const unsigned int &N, arma::uvec &i_index, const arma::uvec &groups, const bool &robust, const bool &parallel)
{
    // Construct a vector with one element per cross-sectional individual
    const auto rows = unitRows(i_index, N);
    std::vector<arma::mat> XMat_vec(N);
    std::vector<arma::vec> y_vec(N);
    arma::uvec ind_seq;
    for (unsigned int i = 0; i < N; i++)
    {
        ind_seq = rows[i];
        XMat_vec[i] = X.rows(ind_seq);
        y_vec[i] = y.elem(ind_seq);
    }
    // Iterate over a certain grouping
    unsigned int nGroups = arma::max(groups);
    std::vector<arma::mat> XMat_tilde_vec(nGroups);
    std::vector<arma::mat> XtX_tilde_vec(nGroups);
    arma::mat beta_mat = arma::zeros<arma::mat>(N, X.n_cols);
    // Precompute, per group, the list of individual indices and the row total
    std::vector<std::vector<unsigned int>> group_members(nGroups);
    std::vector<arma::uword> group_size(nGroups, 0);
    for (unsigned int j = 0; j < N; ++j)
    {
        unsigned int g = groups[j] - 1;
        group_members[g].push_back(j);
        group_size[g] += XMat_vec[j].n_rows;
    }
    const arma::uword X_ncols = X.n_cols;
    if (parallel && nGroups >= 50)
    {
        BetaWorker betaWorker(XMat_vec, y_vec, group_members, group_size, X_ncols, robust, beta_mat, XMat_tilde_vec, XtX_tilde_vec);
        parallelFor(0, nGroups, betaWorker);
    }
    else
    {
        for (unsigned int i = 0; i < nGroups; i++)
        {
            const std::vector<unsigned int> &members = group_members[i];
            arma::mat groupMatrix(group_size[i], X_ncols);
            arma::vec group_y(group_size[i]);
            arma::uword row_start = 0;
            for (unsigned int j : members)
            {
                const arma::uword rs = XMat_vec[j].n_rows;
                groupMatrix.rows(row_start, row_start + rs - 1) = XMat_vec[j];
                group_y.subvec(row_start, row_start + rs - 1) = y_vec[j];
                row_start += rs;
            }
            arma::mat Xt_tilde = groupMatrix.t();
            arma::mat XtX_tilde = Xt_tilde * groupMatrix;
            XMat_tilde_vec[i] = groupMatrix;
            XtX_tilde_vec[i] = XtX_tilde;
            arma::vec Xty_tilde = Xt_tilde * group_y;
            arma::vec beta;
            if (robust)
            {
                beta = ols_naive(XtX_tilde, Xty_tilde);
            }
            else
            {
                beta = ols_chol(XtX_tilde, Xty_tilde);
            }
            beta_mat.row(i) = beta.t();
        }
    }

    // Create the final block matrices
    arma::sp_mat X_tilde = buildBlockDiag(XMat_tilde_vec);
    arma::sp_mat XtX = buildBlockDiag(XtX_tilde_vec);
    return std::make_tuple(X_tilde, XtX, arma::vectorise(beta_mat.t()));
}

// inverts the error var-cov matrix for each group
arma::sp_mat invertV(const arma::mat &V, const unsigned int &q)
{
    unsigned int N = V.n_rows / q;
    std::vector<arma::mat> W_list(N);
    arma::mat V_red, W_red;
    // V is a block matrix of group-wise error var-cov matrices. Each block is
    // a residual outer-product, typically rank-deficient — pinv is the safe
    // fallback. Try Cholesky-based inversion first for well-conditioned cases.
    for (unsigned int i = 0; i < N; i++)
    {
        V_red = V.submat(i * q, i * q, (i + 1) * q - 1, (i + 1) * q - 1);
        if (!arma::inv_sympd(W_red, V_red)) {
            W_red = arma::pinv(V_red);
        }
        W_list[i] = W_red;
    }
    arma::sp_mat W = buildBlockDiag(W_list);
    return W;
}

// Compute the weight matrix for the GMM
arma::sp_mat getW(const arma::mat &X_block, arma::mat &Z_block, const arma::vec &y, const unsigned int &q)
{
    // Initial estimate with an identity weight matrix
    arma::mat Xt = X_block.t() * Z_block * Z_block.t();
    arma::mat XtX = Xt * X_block;
    arma::vec Xty = Xt * y;
    arma::vec beta = arma::solve(XtX + .05 / sqrt(y.n_elem), Xty);
    // Obtain the (group-wise) var-cov matrix of the residuals
    arma::vec u = y - X_block * beta;
    arma::mat V = Z_block.t() * u * u.t() * Z_block;
    // Use the inverse as the subsequent weight matrix (tossing all matrices off the diagonal)
    arma::sp_mat W = invertV(V, q);
    return W;
}

struct AlphaWorker : public Worker
{
    const std::vector<arma::mat> &XMat_vec;
    const std::vector<arma::vec> &y_vec;
    const std::vector<std::vector<unsigned int>> &group_members;
    const std::vector<arma::uword> &group_size;
    const arma::uword X_ncols;
    const bool &robust;
    arma::mat &alpha_mat;
    const arma::mat &penalty;
    arma::vec *edf_out;

    AlphaWorker(const std::vector<arma::mat> &XMat_vec, const std::vector<arma::vec> &y_vec, const std::vector<std::vector<unsigned int>> &group_members, const std::vector<arma::uword> &group_size, const arma::uword X_ncols, const bool &robust, arma::mat &alpha_mat, const arma::mat &penalty, arma::vec *edf_out)
        : XMat_vec(XMat_vec), y_vec(y_vec), group_members(group_members), group_size(group_size), X_ncols(X_ncols), robust(robust), alpha_mat(alpha_mat), penalty(penalty), edf_out(edf_out) {}

    void operator()(std::size_t begin, std::size_t end)
    {
        for (unsigned int k = begin; k < end; k++)
        {
            const std::vector<unsigned int> &members = group_members[k];
            arma::mat groupX(group_size[k], X_ncols);
            arma::vec groupy(group_size[k]);
            arma::uword row_start = 0;
            for (unsigned int j : members)
            {
                const arma::uword rs = XMat_vec[j].n_rows;
                groupX.rows(row_start, row_start + rs - 1) = XMat_vec[j];
                groupy.subvec(row_start, row_start + rs - 1) = y_vec[j];
                row_start += rs;
            }
            arma::mat groupXt = groupX.t();
            arma::mat groupXtX = groupXt * groupX;
            arma::vec groupXty = groupXt * groupy;
            arma::vec alpha_group;
            if (penalty.n_elem > 0)
            {
                // Penalized normal equations: (Z'Z + lambda * P) xi = Z'y.
                // pinv is load-bearing: with an intercept, the demeaned partition-of-unity
                // direction lies in null(Z'Z) and null(P), so the sum remains singular
                arma::mat XtX_pen = groupXtX + penalty;
                arma::mat XtX_pen_inv = arma::pinv(XtX_pen);
                alpha_group = XtX_pen_inv * groupXty;
                if (edf_out != nullptr)
                {
                    // Effective degrees of freedom: tr[(Z'Z + lambda * P)^-1 Z'Z]
                    (*edf_out)(k) = arma::trace(XtX_pen_inv * groupXtX);
                }
            }
            else if (robust)
            {
                alpha_group = ols_naive(groupXtX, groupXty);
            }
            else
            {
                alpha_group = ols_chol(groupXtX, groupXty);
            }
            alpha_mat.row(k) = alpha_group.t();
        }
    }
};

// Group-wise OLS estimation, optionally with an additive penalty matrix on the normal equations
arma::mat getGroupwiseOLS(const arma::vec &y, const arma::mat &X, const unsigned int &N, arma::uvec &i_index, const arma::uvec &groups, const unsigned int &p, const bool robust, const bool &parallel, const arma::mat &penalty = arma::mat(), arma::vec *edf_out = nullptr)
{
    // Construct a vector with one element per cross-sectional individual
    const auto rows = unitRows(i_index, N);
    std::vector<arma::mat> XMat_vec(N);
    std::vector<arma::vec> y_vec(N);
    // Construct a matrix with one row per group
    arma::uvec ind_seq;
    for (unsigned int i = 0; i < N; i++)
    {
        ind_seq = rows[i];
        XMat_vec[i] = X.rows(ind_seq);
        y_vec[i] = y.elem(ind_seq);
    }

    // Impose a certain grouping
    unsigned int nGroups = arma::max(groups);
    arma::mat alpha_mat = arma::zeros<arma::mat>(nGroups, p);
    // Precompute, per group, the list of individual indices and the row total
    std::vector<std::vector<unsigned int>> group_members(nGroups);
    std::vector<arma::uword> group_size(nGroups, 0);
    for (unsigned int j = 0; j < N; ++j)
    {
        unsigned int g = groups[j] - 1;
        group_members[g].push_back(j);
        group_size[g] += XMat_vec[j].n_rows;
    }
    const arma::uword X_ncols = X.n_cols;
    if (parallel && nGroups >= 50)
    {
        AlphaWorker alphaWorker(XMat_vec, y_vec, group_members, group_size, X_ncols, robust, alpha_mat, penalty, edf_out);
        parallelFor(0, nGroups, alphaWorker);
    }
    else
    {
        for (unsigned int k = 0; k < nGroups; k++)
        {
            const std::vector<unsigned int> &members = group_members[k];
            arma::mat groupX(group_size[k], X_ncols);
            arma::vec groupy(group_size[k]);
            arma::uword row_start = 0;
            for (unsigned int j : members)
            {
                const arma::uword rs = XMat_vec[j].n_rows;
                groupX.rows(row_start, row_start + rs - 1) = XMat_vec[j];
                groupy.subvec(row_start, row_start + rs - 1) = y_vec[j];
                row_start += rs;
            }
            arma::mat groupXt = groupX.t();
            arma::mat groupXtX = groupXt * groupX;
            arma::vec groupXty = groupXt * groupy;
            arma::vec alpha_group;
            if (penalty.n_elem > 0)
            {
                // Penalized normal equations: (Z'Z + lambda * P) xi = Z'y.
                // pinv is load-bearing: with an intercept, the demeaned partition-of-unity
                // direction lies in null(Z'Z) and null(P), so the sum remains singular
                arma::mat XtX_pen = groupXtX + penalty;
                arma::mat XtX_pen_inv = arma::pinv(XtX_pen);
                alpha_group = XtX_pen_inv * groupXty;
                if (edf_out != nullptr)
                {
                    // Effective degrees of freedom: tr[(Z'Z + lambda * P)^-1 Z'Z]
                    (*edf_out)(k) = arma::trace(XtX_pen_inv * groupXtX);
                }
            }
            else if (robust)
            {
                alpha_group = ols_naive(groupXtX, groupXty);
            }
            else
            {
                alpha_group = ols_chol(groupXtX, groupXty);
            }
            alpha_mat.row(k) = alpha_group.t();
        }
    }

    return alpha_mat;
}

// Computes the post-lasso estimates based on an estimated grouping.
// An optional additive penalty matrix on the normal equations (smoothness
// penalty) is only supported for the PLS branch; PGMM ignores it.
arma::mat getAlpha(const arma::mat &X, const arma::vec &y, arma::mat &Z, const std::string &method, const unsigned int &N, arma::uvec &i_index, const unsigned int &p, const arma::uvec &groups_hat, const bool robust, const bool &parallel, const arma::mat &penalty = arma::mat(), arma::vec *edf_out = nullptr)
{
    // Compute the post-lasso estimates
    arma::vec alpha, y_tilde;
    std::vector<arma::vec> y_vec(N);
    std::vector<std::pair<int, int>> group_index_pairs(N);
    arma::uvec ind_seq;
    arma::mat groupZ, W, groupX, groupXt, alpha_mat;
    if (method == "PGMM")
    {
        const auto rows = unitRows(i_index, N);
        // Order the individuals in the dependent variable vector according to the groups
        // Create a vector of pairs where the first element of each pair is the group and the second element is the original index
        for (unsigned int i = 0; i < N; i++)
        {
            ind_seq = rows[i];
            y_vec[i] = y.elem(ind_seq);
            group_index_pairs[i] = std::make_pair(groups_hat[i], i);
        }
        // Sort the vector of pairs based on the group
        std::sort(group_index_pairs.begin(), group_index_pairs.end());
        // Create a new y vector where the entries are sorted based on the group structure
        for (unsigned int i = 0; i < group_index_pairs.size(); ++i)
        {
            y_tilde = arma::join_cols(y_tilde, y_vec[group_index_pairs[i].second]);
        }
        // Construct the regressors matrices
        groupX = buildDiagX_block(X, N, i_index, groups_hat);
        groupZ = buildDiagX_block(Z, N, i_index, groups_hat);
        // W = getW(groupX, groupZ, y_tilde, Z.n_cols);
        W = arma::eye<arma::mat>(groupZ.n_cols, groupZ.n_cols);
        groupXt = groupX.t() * groupZ * W * groupZ.t();
        // Compute the post-lasso estimates
        alpha = arma::solve(groupXt * groupX + .05 / sqrt(y.n_elem), groupXt * y_tilde);
        alpha_mat = arma::reshape(alpha, p, alpha.n_elem / p).t();
    }
    else
    {
        alpha_mat = getGroupwiseOLS(y, X, N, i_index, groups_hat, p, robust, parallel, penalty, edf_out);
    }
    return alpha_mat;
}

// Splits the observed time periods of a NT x p matrix in half per individual
arma::mat splitMatInHalf(const arma::mat &X, const unsigned int &N, arma::uvec &i_index, const unsigned int &half)
{
    // Two-pass: first collect all kept row indices, then extract once
    const auto rows = unitRows(i_index, N);
    std::vector<arma::uvec> idx_chunks(N);
    arma::uword total_rows = 0;
    for (unsigned int i = 0; i < N; i++)
    {
        arma::uvec ind_seq = rows[i];
        unsigned int half_ind = ind_seq.n_elem / 2;
        unsigned int start = (half == 1) ? 0 : half_ind;
        unsigned int end = start + half_ind - 1;
        idx_chunks[i] = ind_seq.subvec(start, end);
        total_rows += idx_chunks[i].n_elem;
    }
    arma::uvec idx(total_rows);
    arma::uword pos = 0;
    for (unsigned int i = 0; i < N; ++i)
    {
        const arma::uword k = idx_chunks[i].n_elem;
        if (k == 0) continue;
        idx.subvec(pos, pos + k - 1) = idx_chunks[i];
        pos += k;
    }
    return X.rows(idx);
}

// Splits the observed time periods of a NT vector in half per individual
arma::vec splitVecInHalf(const arma::vec &X, const unsigned int &N, arma::uvec &i_index, const unsigned int &half)
{
    const auto rows = unitRows(i_index, N);
    std::vector<arma::uvec> idx_chunks(N);
    arma::uword total = 0;
    for (unsigned int i = 0; i < N; i++)
    {
        arma::uvec ind_seq = rows[i];
        unsigned int half_ind = ind_seq.n_elem / 2;
        unsigned int start = (half == 1) ? 0 : half_ind;
        unsigned int end = start + half_ind - 1;
        idx_chunks[i] = ind_seq.subvec(start, end);
        total += idx_chunks[i].n_elem;
    }
    arma::uvec idx(total);
    arma::uword pos = 0;
    for (unsigned int i = 0; i < N; ++i)
    {
        const arma::uword k = idx_chunks[i].n_elem;
        if (k == 0) continue;
        idx.subvec(pos, pos + k - 1) = idx_chunks[i];
        pos += k;
    }
    return X.elem(idx);
}

// Obtain the first half of the index vector per individual
arma::uvec splitIndexInHalf(arma::uvec &i_index, const unsigned int &half)
{
    arma::uvec unique_i = arma::unique(i_index);
    std::map<arma::uword, std::vector<arma::uword>> rows;
    for (arma::uword r = 0; r < i_index.n_elem; ++r)
        rows[i_index[r]].push_back(r);
    std::vector<arma::uvec> idx_chunks(unique_i.n_elem);
    arma::uword total = 0;
    for (unsigned int i = 0; i < unique_i.n_elem; i++)
    {
        const auto &bucket = rows[unique_i[i]];
        arma::uvec ind_seq(bucket.size());
        std::copy(bucket.begin(), bucket.end(), ind_seq.begin());
        unsigned int half_ind = ind_seq.n_elem / 2;
        unsigned int start = (half == 1) ? 0 : half_ind;
        unsigned int end = start + half_ind - 1;
        idx_chunks[i] = ind_seq.subvec(start, end);
        total += idx_chunks[i].n_elem;
    }
    arma::uvec idx(total);
    arma::uword pos = 0;
    for (unsigned int i = 0; i < unique_i.n_elem; ++i)
    {
        const arma::uword k = idx_chunks[i].n_elem;
        if (k == 0) continue;
        idx.subvec(pos, pos + k - 1) = idx_chunks[i];
        pos += k;
    }
    return i_index.elem(idx);
}

// Drops either the first or the last observed time period of a NT x p matrix per individual
arma::mat deleteObsMat(const arma::mat &X, const unsigned int &N, arma::uvec &i_index, const bool first)
{
    const auto rows = unitRows(i_index, N);
    std::vector<arma::uvec> idx_chunks(N);
    arma::uword total_rows = 0;
    for (unsigned int i = 0; i < N; i++)
    {
        arma::uvec ind_seq = rows[i];
        if (first)
        {
            ind_seq.shed_row(0);
        }
        else
        {
            ind_seq.shed_row(ind_seq.n_elem - 1);
        }
        idx_chunks[i] = ind_seq;
        total_rows += ind_seq.n_elem;
    }
    arma::uvec idx(total_rows);
    arma::uword pos = 0;
    for (unsigned int i = 0; i < N; ++i)
    {
        const arma::uword k = idx_chunks[i].n_elem;
        if (k == 0) continue;
        idx.subvec(pos, pos + k - 1) = idx_chunks[i];
        pos += k;
    }
    return X.rows(idx);
}

// Net out fixed effects
std::vector<arma::mat> netFE(arma::vec &y, arma::mat &X, const std::string &method, const unsigned int &N, arma::uvec &i_index)
{
    arma::mat (*netFEMat)(const arma::mat &, unsigned int, const arma::uvec &);
    arma::vec (*netFEVec)(const arma::vec &, unsigned int, const arma::uvec &);
    if (method == "PLS")
    {
        netFEMat = &demeanIndMat;
        netFEVec = &demeanIndVec;
    }
    else
    {
        netFEMat = &fdIndMat;
        netFEVec = &fdIndVec;
    }

    arma::mat y_tilde = netFEVec(y, N, i_index);

    arma::mat X_tilde = netFEMat(X, N, i_index);
    std::vector<arma::mat> data(2);
    data[0] = y_tilde;
    data[1] = X_tilde;
    return data;
}

// Deletes one individual observation from the cross-sectional index vector in case the number of observations per individual is uneven
arma::uvec getEvenT_index(arma::uvec &i_index, const unsigned int N)
{
    const auto rows = unitRows(i_index, N);
    std::vector<arma::uvec> idx_chunks(N);
    arma::uword total = 0;
    for (unsigned int i = 0; i < N; i++)
    {
        arma::uvec ind_seq = rows[i];
        if (ind_seq.n_elem % 2 != 0)
        {
            ind_seq.shed_row(ind_seq.n_elem - 1);
        }
        idx_chunks[i] = ind_seq;
        total += ind_seq.n_elem;
    }
    arma::uvec idx(total);
    arma::uword pos = 0;
    for (unsigned int i = 0; i < N; ++i)
    {
        const arma::uword k = idx_chunks[i].n_elem;
        if (k == 0) continue;
        idx.subvec(pos, pos + k - 1) = idx_chunks[i];
        pos += k;
    }
    return i_index.elem(idx);
}

// Deletes one individual observation from the a vector in case the number of observations per individual is uneven
arma::vec getEvenT_vec(const arma::vec &X, const unsigned int &N, arma::uvec i_index)
{
    const auto rows = unitRows(i_index, N);
    std::vector<arma::uvec> idx_chunks(N);
    arma::uword total = 0;
    for (unsigned int i = 0; i < N; i++)
    {
        arma::uvec ind_seq = rows[i];
        if (ind_seq.n_elem % 2 != 0)
        {
            ind_seq.shed_row(ind_seq.n_elem - 1);
        }
        idx_chunks[i] = ind_seq;
        total += ind_seq.n_elem;
    }
    arma::uvec idx(total);
    arma::uword pos = 0;
    for (unsigned int i = 0; i < N; ++i)
    {
        const arma::uword k = idx_chunks[i].n_elem;
        if (k == 0) continue;
        idx.subvec(pos, pos + k - 1) = idx_chunks[i];
        pos += k;
    }
    return X.elem(idx);
}

// Deletes one individual observation from the a matrix in case the number of observations per individual is uneven
arma::mat getEvenT_mat(const arma::mat &X, const unsigned int &N, arma::uvec i_index)
{
    const auto rows = unitRows(i_index, N);
    std::vector<arma::uvec> idx_chunks(N);
    arma::uword total = 0;
    for (unsigned int i = 0; i < N; i++)
    {
        arma::uvec ind_seq = rows[i];
        if (ind_seq.n_elem % 2 != 0)
        {
            ind_seq.shed_row(ind_seq.n_elem - 1);
        }
        idx_chunks[i] = ind_seq;
        total += ind_seq.n_elem;
    }
    arma::uvec idx(total);
    arma::uword pos = 0;
    for (unsigned int i = 0; i < N; ++i)
    {
        const arma::uword k = idx_chunks[i].n_elem;
        if (k == 0) continue;
        idx.subvec(pos, pos + k - 1) = idx_chunks[i];
        pos += k;
    }
    return X.rows(idx);
}

// Compute the Split-panel Jackknife bias corrected estimates
arma::mat spjCorrec(const arma::mat &alpha_mat, arma::mat &X, arma::vec &y, arma::mat &Z, const unsigned int &N, arma::uvec &i_index, const unsigned int &p, const arma::uvec &groups_hat, const std::string &method, const bool &parallel)
{
    // Discard the last time period in case n_periods is not even
    arma::uvec i_index_trunc = getEvenT_index(i_index, N);
    arma::mat X_trunc = getEvenT_mat(X, N, i_index);
    arma::vec y_trunc = getEvenT_vec(y, N, i_index);
    arma::mat Z_trunc;
    if (method == "PGMM")
    {
        Z_trunc = getEvenT_mat(Z, N, i_index);
    }

    // Pull the number of groups
    unsigned int K_hat = arma::max(groups_hat);
    // Initialize
    arma::cube alpha_cube(K_hat, p, 2);
    arma::mat X_half, alpha_half, X_half_tilde, Z_half, Z_half_tilde;
    arma::vec y_half, y_half_tilde;
    arma::uvec i_index_tilde, i_index_half;
    if (method == "PGMM")
    {
        i_index_tilde = deleteOneObsperI(i_index_trunc);
    }
    else
    {
        i_index_tilde = i_index_trunc;
    }
    // Compute the bias correction
    for (unsigned int i = 1; i < 3; i++)
    {
        // Split y and X in half - per individual
        X_half = splitMatInHalf(X_trunc, N, i_index_trunc, i);
        y_half = splitVecInHalf(y_trunc, N, i_index_trunc, i);
        i_index_half = splitIndexInHalf(i_index_trunc, i);
        // Net out fixed effects
        std::vector<arma::mat> data = netFE(y_half, X_half, method, N, i_index_half);
        y_half_tilde = data[0];
        X_half_tilde = data[1];
        if (method == "PGMM")
        {
            Z_half = splitMatInHalf(Z_trunc, N, i_index_trunc, i);
            Z_half_tilde = deleteObsMat(Z_half, N, i_index_half, TRUE);
            i_index_half = deleteOneObsperI(i_index_half);
        }
        // Estimate
        alpha_half = getAlpha(X_half_tilde, y_half_tilde, Z_half_tilde, method, N, i_index_half, p, groups_hat, FALSE, parallel);
        // Store
        alpha_cube.slice(i - 1) = alpha_half;
    }
    // Take the mean across panel halves
    arma::mat alpha_mean = arma::mean(alpha_cube, 2);
    // Apply the correction
    arma::mat alpha_correc = 2 * alpha_mat - alpha_mean;
    return alpha_correc;
}

// Relabel a vector of an estimated grouping to be increasing and consecutive in numeric labels
arma::uvec relabelGroups(const arma::uvec &groups)
{
    std::map<int, int> labels;
    int nextLabel = 1;
    arma::uvec groups_relabel(groups.n_elem);
    for (unsigned int i = 0; i < groups.n_elem; ++i)
    {
        if (groups[i] != 0)
        {
            if (labels.count(groups[i]) == 0)
            {
                labels[groups[i]] = nextLabel++;
            }
            groups_relabel[i] = labels[groups[i]];
        }
    }
    return groups_relabel;
}

// Assigns individuals to groups based on the estimated parameter differences.
// Union-find over the N individuals: every pair (i,j) with ||delta_ij|| < tol
// unions i with j. The legacy two-pass nested-merge scheme produced the same
// partition; the canonical labels emerge from a left-to-right relabel that
// assigns the next consecutive integer to each root's first occurrence —
// identical to what relabelGroups did to the legacy output.
arma::uvec getGroups(const arma::vec &beta, const unsigned int &p, const unsigned int &N, const double &tol)
{
    // DSU (union-find) with path compression + union by rank
    std::vector<unsigned int> parent(N), rnk(N, 0);
    for (unsigned int i = 0; i < N; ++i) parent[i] = i;
    auto find_root = [&](unsigned int x) -> unsigned int {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    };
    auto union_sets = [&](unsigned int a, unsigned int b) {
        a = find_root(a);
        b = find_root(b);
        if (rnk[a] < rnk[b]) std::swap(a, b);
        parent[b] = a;
        if (rnk[a] == rnk[b]) rnk[a]++;
    };

    unsigned int components = N;
    for (unsigned int i = 0; i < N && components > 1; ++i) {
        for (unsigned int j = i + 1; j < N && components > 1; ++j) {
            if (find_root(i) == find_root(j)) continue;
            const arma::uword i0 = static_cast<arma::uword>(i) * p;
            const arma::uword j0 = static_cast<arma::uword>(j) * p;
            const arma::vec difference = beta.subvec(i0, i0 + p - 1) -
                                         beta.subvec(j0, j0 + p - 1);
            if (arma::norm(difference, "fro") < tol) {
                union_sets(i, j);
                --components;
            }
        }
    }

    // Assign consecutive labels in order of first occurrence per individual.
    // This reproduces relabelGroups' canonical labeling.
    arma::uvec groups_hat(N);
    std::map<unsigned int, unsigned int> root_to_label;
    unsigned int next_label = 1;
    for (unsigned int i = 0; i < N; ++i) {
        unsigned int r = find_root(i);
        auto it = root_to_label.find(r);
        if (it == root_to_label.end()) {
            root_to_label[r] = next_label;
            groups_hat[i] = next_label;
            ++next_label;
        } else {
            groups_hat[i] = it->second;
        }
    }
    return groups_hat;
}

// Obtain the sum of squared residuals of some post-lasso estimates
float getSSQ(const arma::vec &y, const arma::mat &X, const arma::mat alpha, const arma::uvec groups, const unsigned int &N, arma::uvec &i_index)
{
    const auto rows = unitRows(i_index, N);
    arma::uvec individuals = arma::linspace<arma::uvec>(1, N, N);
    arma::mat X_i;
    arma::vec y_i;
    arma::rowvec alpha_vec;
    arma::uvec ind_seq;
    // Compute the ssq
    float ssq_sum = 0;
    for (unsigned int i = 0; i < N; ++i)
    {
        alpha_vec = alpha.row(groups[i] - 1);
        ind_seq = rows[i];
        y_i = y.elem(ind_seq);
        X_i = X.rows(ind_seq);
        ssq_sum += arma::sum(arma::pow(y_i - X_i * alpha_vec.t(), 2));
    }
    float ssq = ssq_sum / y.n_elem;
    return ssq;
}

// Allocate individuals that are part of trivial groups to the best-fitting non-trivial group.
// The optional penalty matrix keeps candidate refits consistent with a penalized post-lasso.
arma::uvec mergeTrivialGroups(arma::uvec &groups_hat, const arma::vec &y, const arma::mat &X, arma::mat &Z, const std::string &method, const float &min_group_frac, const unsigned int &N, arma::uvec &i_index, const unsigned int &p, const bool robust, const bool &parallel, const arma::mat &penalty = arma::mat())
{
    int limit = std::floor(min_group_frac * N);
    // Identify trivial and non-trivial groups
    arma::uvec unique_groups = arma::unique(groups_hat);
    arma::uvec groupCardinality = arma::hist(groups_hat, unique_groups);
    arma::uvec trivialGroups_ind = arma::find(groupCardinality < limit);
    arma::uvec nonTrivialGroups_ind = arma::find(groupCardinality >= limit);
    arma::uvec trivialGroups = unique_groups.elem(trivialGroups_ind);
    arma::uvec nonTrivialGroups = unique_groups.elem(nonTrivialGroups_ind);
    arma::uvec trivialInd;
    if (trivialGroups.n_elem == 0 || nonTrivialGroups.n_elem == 0)
    {
        return groups_hat;
    }
    else
    {
        // Get the indices of individuals part of trivial groups
        for (unsigned int i = 0; i < trivialGroups.n_elem; ++i)
        {
            trivialInd = arma::join_cols(trivialInd, arma::find(groups_hat == trivialGroups(i)));
        }
        // Iterate over all individuals part of trivial groups
        arma::uvec groups_hat_tmp, groups_hat_tmp_label;
        for (unsigned int i = 0; i < trivialInd.n_elem; ++i)
        {
            arma::vec ssq_vec(nonTrivialGroups.n_elem);
            // Find them a new home by iterating over all non-trivial group
            for (unsigned int j = 0; j < nonTrivialGroups.n_elem; ++j)
            {
                groups_hat_tmp = groups_hat;
                groups_hat_tmp(trivialInd(i)) = nonTrivialGroups(j);
                groups_hat_tmp_label = relabelGroups(groups_hat_tmp);
                arma::mat alpha_tmp = getAlpha(X, y, Z, method, N, i_index, p, groups_hat_tmp_label, robust, parallel, penalty);
                ssq_vec(j) = getSSQ(y, X, alpha_tmp, groups_hat_tmp_label, N, i_index);
            }
            // Select the non-trivial group with the best fit
            groups_hat(trivialInd(i)) = nonTrivialGroups(arma::index_min(ssq_vec));
        }
        return relabelGroups(groups_hat);
    }
}

// PAGFL routine
// `gc` carries the global block; empty (gc.active == false) leaves every legacy path
// byte-identical. `X_global` is the RAW, pre-within global design, needed only by the
// split-panel jackknife, which like spjCorrec works from raw X and y. NOTE: `q` is the
// PGMM instrument count, NOT the global block size -- use gc.q_star for the latter.
AlgoResult pagfl_algo(arma::vec &y, arma::vec &y_tilde, arma::mat &X, arma::mat &X_tilde, arma::vec &invXcovY, arma::mat &invXcov, const std::string &method, arma::mat &Z, arma::mat &Z_tilde, const arma::vec &delta_ini, const arma::vec &omega, arma::vec &v_old, arma::uvec i_index, const arma::uvec &t_index, const unsigned int &N, const unsigned int &n, const unsigned int &p, const unsigned int &q, unsigned int &n_periods, const bool &bias_correc, const double &lambda, const double &min_group_frac, const unsigned int &max_iter, const double &tol_convergence, const double &tol_group, const double &varrho, const bool &parallel, const bool &verbose, const GlobalCache &gc, const arma::mat &X_global, const bool &spj_feasible, const IndCache &ic, const arma::mat &X_ind)
{

    //------------------------------//
    // Preliminaries                //
    //------------------------------//

    float lambda_star;
    if (method == "PLS")
    {
        lambda_star = n_periods * lambda / (2 * N);
    }
    else
    {
        lambda_star = std::pow(n_periods, 2) * lambda / (2 * N);
    }
    arma::vec ada_weights = omega * lambda_star / varrho;
    arma::vec delta = delta_ini;
    v_old.zeros();
    unsigned int iter = 0;
    unsigned int convergence_perc_out_old = 0;
    arma::vec resid, v_new, beta;
    double resid_norm;
    bool convergence_ind;
    unsigned int progress_increment, convergence_perc_out, convergence_perc;
    std::unique_ptr<RcppThread::ProgressBar> progress_bar;
    if (verbose) {
        progress_bar.reset(new RcppThread::ProgressBar(10000, 1));
    }

    //------------------------------//
    // Run the algorithm            //
    //------------------------------//

    for (unsigned int i = 0; i < max_iter; i++)
    {
        // Update the ...
        // parameter estimates (sec. 5.1/ 5.2 step 2a)
        beta = getBeta(invXcovY, invXcov, varrho, v_old, delta, N, p);
        // parameter differences (step 2b)
        delta = getDelta(ada_weights, beta, v_old, varrho, N, p, parallel);
        // Lagrangian parameters (step 2c)
        resid = pairDifferences(beta, N, p) - delta;
        v_new = v_old + varrho * resid;
        // Check for convergence (step 2d)
        resid_norm = arma::norm(resid, "fro");
        convergence_perc = tol_convergence / resid_norm;
        if (verbose)
        {
          convergence_perc_out = std::floor(convergence_perc * 10000);
          convergence_perc_out = (convergence_perc_out > 10000) ? 10000 : convergence_perc_out;

          if (convergence_perc_out > convergence_perc_out_old)
          {
            progress_increment = convergence_perc_out - convergence_perc_out_old;
            for (unsigned int a = 0; a < progress_increment; a++)
            {
              (*progress_bar)++;
            }
          }
          convergence_perc_out_old = convergence_perc_out;
        }
        iter++;
        convergence_ind = resid_norm < tol_convergence;

        if (convergence_ind) break;
        v_old = v_new;
    }

    //------------------------------//
    // Pull the grouping            //
    //------------------------------//

    // Assign preliminary group adherences
    arma::uvec groups_hat_prelim = getGroups(beta, p, N, tol_group);

    // Kick out trivial groups
    arma::uvec groups_hat;
    if (min_group_frac > 0.0)
    {
        // robust = TRUE on the global path so thetaGlobal's pinv and getGroupwiseOLS agree
        // on the same Gram; getSSQGlobal also carries a double accumulator, which matters
        // more here than in fuse_time because candidate groupings differ less in relative fit
        groups_hat = gc.active
                         ? mergeTrivialGroupsGlobal(groups_hat_prelim, y_tilde, X_tilde, min_group_frac, N, i_index, p, TRUE, parallel, arma::mat(), gc, ic)
                         : mergeTrivialGroups(groups_hat_prelim, y_tilde, X_tilde, Z_tilde, method, min_group_frac, N, i_index, p, FALSE, parallel);
    }
    else
    {
        groups_hat = groups_hat_prelim;
    }
    // Get the total number of groups
    int K_hat = arma::max(groups_hat);

    //------------------------------//
    // Post lasso estimates         //
    //------------------------------//

    // theta is re-estimated here, never carried over from the ADMM: the ADMM theta inherits
    // O(lambda) fused-Lasso shrinkage bias, which the coupling transmits into every alpha_k
    arma::vec theta_hat;
    arma::mat psi_hat;
    arma::mat alpha_mat;
    if (gc.active)
    {
        alpha_mat = getAlphaGlobal(X_tilde, y_tilde, N, i_index, p, groups_hat, TRUE, parallel,
                                   arma::mat(), gc, ic, theta_hat, &psi_hat);
    }
    else
    {
        alpha_mat = getAlpha(X_tilde, y_tilde, Z_tilde, method, N, i_index, p, groups_hat, FALSE, parallel);
    }
    // Apply Split-panel Jackknife bias correction
    if (bias_correc && (!gc.active || spj_feasible))
    {
        arma::uvec i_index_tilde;
        if (method == "PGMM")
        {
            i_index_tilde = addOneObsperI(i_index);
        }
        else
        {
            i_index_tilde = i_index;
        }
        if (gc.active)
        {
            // Both blocks, jointly re-solved per half. Feasibility was decided once in the
            // serial preamble -- all-or-none across the grid, so it cannot bias K_hat
            SpjGlobalResult spj = spjCorrecGlobal(alpha_mat, theta_hat, psi_hat, X, y, X_global,
                                                  X_ind, N, i_index_tilde, p, groups_hat,
                                                  parallel, gc.q_star, ic.q_ind,
                                                  gc.P_Q.is_empty(), ic.P_W.is_empty());
            alpha_mat = spj.alpha;
            theta_hat = spj.theta;
            psi_hat = spj.psi;
        }
        else
        {
            alpha_mat = spjCorrec(alpha_mat, X, y, Z, N, i_index_tilde, p, groups_hat, method, parallel);
        }
    }

    //------------------------------//
    // Output                       //
    //------------------------------//

    AlgoResult output;
    output.alpha_hat = alpha_mat;
    output.K_hat = K_hat;
    output.groups_hat = groups_hat;
    output.iter = iter;
    output.convergence_ind = convergence_ind;
    output.theta_hat = theta_hat;
    output.psi_hat = psi_hat;
    return output;
}

// Compute the BIC IC
ICResult IC(const unsigned int &K, const arma::mat &alpha_hat, const arma::uvec &groups, arma::vec &y_tilde, arma::mat &X_tilde, const double &rho, const unsigned int &N, arma::uvec &i_index, const bool &fit_log, const bool materialize = true)
{
    const auto rows = unitRows(i_index, N);
    // Compute the penalty term
    int p = alpha_hat.n_cols;
    double penalty = rho * p * K;

    // Compute the fitness term
    arma::vec fit, resid;
    if (materialize) {
        fit.set_size(y_tilde.n_elem);
        resid.set_size(y_tilde.n_elem);
    }
    arma::vec y_i, resid_i, fit_i;
    arma::rowvec alpha_vec;
    arma::uvec ind_seq;
    arma::mat X_i;
    arma::vec msr_i;
    float msr_sum = 0;
    for (unsigned int i = 0; i < N; ++i)
    {
        alpha_vec = alpha_hat.row(groups[i] - 1);
        ind_seq = rows[i];
        y_i = y_tilde.elem(ind_seq);
        X_i = X_tilde.rows(ind_seq);
        fit_i = X_i * alpha_vec.t();
        resid_i = y_i - fit_i;
        if (materialize) {
            fit(ind_seq) = fit_i;
            resid(ind_seq) = resid_i;
        }
        msr_i = arma::sum(arma::pow(resid_i, 2));
        msr_sum += msr_i(0, 0);
    }
    float msr = msr_sum / y_tilde.n_elem;

    // Construct the IC
    double IC;
    if (fit_log)
    {
        IC = log(msr) + penalty;
    }
    else
    {
        IC = msr + penalty;
    }

    ICResult output;
    output.IC = IC;
    output.fitted = fit;
    output.resid = resid;
    output.msr = msr;
    return output;
}

// Worker that solves one PAGFL lambda per task. Shared inputs are
// captured by reference (read-only after routine setup); v_old and the
// i_index copy are constructed per task. Calls pagfl_algo with
// parallel=false and verbose=false to keep the body R-API-clean and
// to avoid nested RcppParallel dispatch.
struct PagflLambdaWorker : public RcppParallel::Worker
{
    arma::vec &y; arma::vec &y_tilde;
    arma::mat &X; arma::mat &X_tilde;
    arma::vec &invXcovY; arma::mat &invXcov;
    const std::string &method;
    arma::mat &Z; arma::mat &Z_tilde;
    const arma::vec &delta_init; const arma::vec &omega;
    const arma::uvec &i_index_in; const arma::uvec &t_index;
    const unsigned int N, n, p, q;
    unsigned int n_periods_in;          // copied per task; pagfl_algo takes by &
    const bool bias_correc;
    const arma::vec &lambda_vec;
    const double min_group_frac;
    const unsigned int max_iter;
    const double tol_convergence, tol_group, varrho, rho;
    const bool materialize;
    // Read-only after routine setup, so the workers hold them by const reference
    const GlobalCache &gc;
    const arma::mat &X_global;
    const bool spj_feasible;
    const IndCache &ic;
    const arma::mat &X_ind;
    std::vector<AlgoResult> &algo_results;
    std::vector<ICResult>   &ic_results;

    PagflLambdaWorker(arma::vec &y_, arma::vec &y_tilde_, arma::mat &X_, arma::mat &X_tilde_,
                      arma::vec &invXcovY_, arma::mat &invXcov_,
                      const std::string &method_, arma::mat &Z_, arma::mat &Z_tilde_,
                      const arma::vec &delta_init_, const arma::vec &omega_,
                      const arma::uvec &i_index_, const arma::uvec &t_index_,
                      unsigned int N_, unsigned int n_, unsigned int p_, unsigned int q_,
                      unsigned int n_periods_, bool bias_correc_,
                      const arma::vec &lambda_vec_, double min_group_frac_,
                      unsigned int max_iter_, double tol_convergence_, double tol_group_,
                      double varrho_, double rho_, bool materialize_,
                      const GlobalCache &gc_, const arma::mat &X_global_, bool spj_feasible_,
                      const IndCache &ic_, const arma::mat &X_ind_,
                      std::vector<AlgoResult> &algo_results_,
                      std::vector<ICResult> &ic_results_)
        : y(y_), y_tilde(y_tilde_), X(X_), X_tilde(X_tilde_),
          invXcovY(invXcovY_), invXcov(invXcov_),
          method(method_), Z(Z_), Z_tilde(Z_tilde_),
          delta_init(delta_init_), omega(omega_),
          i_index_in(i_index_), t_index(t_index_),
          N(N_), n(n_), p(p_), q(q_), n_periods_in(n_periods_),
          bias_correc(bias_correc_), lambda_vec(lambda_vec_),
          min_group_frac(min_group_frac_), max_iter(max_iter_),
          tol_convergence(tol_convergence_), tol_group(tol_group_),
          varrho(varrho_), rho(rho_), materialize(materialize_),
          gc(gc_), X_global(X_global_), spj_feasible(spj_feasible_),
          ic(ic_), X_ind(X_ind_),
          algo_results(algo_results_), ic_results(ic_results_) {}

    void operator()(std::size_t begin, std::size_t end)
    {
        for (std::size_t l = begin; l < end; l++) {
            arma::vec v_old_local(n, arma::fill::zeros);
            arma::uvec i_index_local = i_index_in;
            unsigned int n_periods_local = n_periods_in;
            algo_results[l] = pagfl_algo(
                y, y_tilde, X, X_tilde, invXcovY, invXcov,
                method, Z, Z_tilde, delta_init, omega, v_old_local,
                i_index_local, t_index, N, n, p, q, n_periods_local, bias_correc,
                lambda_vec[l], min_group_frac, max_iter, tol_convergence, tol_group,
                varrho, /*parallel=*/false, /*verbose=*/false, gc, X_global, spj_feasible,
                ic, X_ind);
            // fit_log = false: pagfl uses the LEVEL form of the IC, msr + penalty. ICGlobal
            // defaults to the log form for fuse_time, so this argument is load bearing --
            // getting it wrong changes lambda_hat and K_hat with no error and no NaN
            ic_results[l] = gc.active
                                ? ICGlobal(algo_results[l].K_hat, algo_results[l].alpha_hat,
                                           algo_results[l].groups_hat, y_tilde, X_tilde, rho, N,
                                           gc, algo_results[l].theta_hat, ic,
                                           algo_results[l].psi_hat, /*fit_log=*/false, materialize)
                                : IC(algo_results[l].K_hat, algo_results[l].alpha_hat,
                                     algo_results[l].groups_hat, y_tilde, X_tilde, rho, N,
                                     i_index_local, /*fit_log=*/false, materialize);
        }
    }
};

// Combine the PAGFL algo and the IC
// [[Rcpp::export]]
Rcpp::List pagfl_routine(arma::vec &y, arma::mat &X, arma::mat &X_global, arma::mat &X_ind, const std::string &method, arma::mat &Z, arma::uvec &i_index, const arma::uvec &t_index, const unsigned int &N, const unsigned int &p_global, const unsigned int &p_ind, const Rcpp::CharacterVector &ind_names, const Rcpp::CharacterVector &i_labels, const bool &bias_correc, const arma::vec &lambda_vec, const double &kappa, const double &min_group_frac, const unsigned int &max_iter, const double &tol_convergence, const double &tol_group, const double &varrho, const double &rho, const bool &parallel, const bool &verbose, const bool compact = false)
{

    //------------------------------//
    // Preliminaries                //
    //------------------------------//

    unsigned int n_periods = arma::max(t_index);
    // The global block concentrates over the least-squares Gram, which the GMM objective
    // does not provide. Enforced in R too; this is the defensive backstop
    if (p_global > 0 && method == "PGMM")
    {
        Rcpp::stop("`global_coef` is only supported for `method = \"PLS\"`");
    }
    if (p_ind > 0 && method == "PGMM")
    {
        Rcpp::stop("`ind_coef` is only supported for `method = \"PLS\"`");
    }
    // Global and individual blocks. Q and W go through the same netFE call as X, so all
    // three are demeaned by one code path with one i_index. Named lvalue: netFE takes
    // arma::mat&
    arma::mat Q(y.n_elem, 0);
    if (p_global > 0)
    {
        Q = X_global;
    }
    arma::mat W_ind(y.n_elem, 0);
    if (p_ind > 0)
    {
        W_ind = X_ind;
    }
    arma::mat XQW = X;
    if (Q.n_cols > 0)
    {
        XQW = arma::mat(join_rows(XQW, Q));
    }
    if (W_ind.n_cols > 0)
    {
        XQW = arma::mat(join_rows(XQW, W_ind));
    }
    std::vector<arma::mat> data = netFE(y, XQW, method, N, i_index);
    arma::vec y_tilde = data[0];
    arma::mat X_tilde = data[1].cols(0, X.n_cols - 1);
    // Slice boundaries come from the built matrices' own n_cols, never from p_global /
    // p_ind arithmetic: R sends a 1x1 NA sentinel for an empty block, which would shift
    // every downstream column
    arma::mat Q_tilde(y.n_elem, 0);
    if (Q.n_cols > 0)
    {
        Q_tilde = data[1].cols(X.n_cols, X.n_cols + Q.n_cols - 1);
    }
    arma::mat W_tilde(y.n_elem, 0);
    if (W_ind.n_cols > 0)
    {
        W_tilde = data[1].cols(X.n_cols + Q.n_cols, X.n_cols + Q.n_cols + W_ind.n_cols - 1);
    }
    arma::mat Z_tilde;
    unsigned int p = X.n_cols;
    unsigned int n = N * (N - 1) * p / 2;
    unsigned int q = Z.n_cols; // PGMM instruments -- NOT the global block, that is gc.q_star
    // Compute some constants

    //------------------------------//
    // Initial estimates            //
    //------------------------------//

    arma::sp_mat X_block, Xt, Z_block, W;
    arma::mat XtX;
    arma::vec beta, u, Xty;
    std::tuple<arma::sp_mat, arma::sp_mat, arma::mat> X_block_vec;
    if (method == "PGMM")
    {
        Z_tilde = deleteObsMat(Z, N, i_index, TRUE);
        i_index = deleteOneObsperI(i_index);
        n_periods = n_periods - 1;
        X_block = buildDiagX_block(X_tilde, N, i_index, arma::regspace<arma::uvec>(1, N));
        Z_block = buildDiagX_block(Z_tilde, N, i_index, arma::regspace<arma::uvec>(1, N));
        // W = getW(X_block, Z_block, y_tilde, q);
        W = arma::eye<arma::mat>(Z_block.n_cols, Z_block.n_cols);
        // Recompute the initial non-penalized beta estimate
        Xt = X_block.t() * Z_block * W * Z_block.t();
        XtX = arma::mat(Xt * X_block + .05 / sqrt(y_tilde.n_elem));
        Xty = Xt * y_tilde;
        beta = arma::solve(XtX, Xty);
    }
    else
    {
        // Build a predictor block matrix. robust = TRUE on the global path: buildDiagX
        // otherwise uses ols_chol, which THROWS on a unit whose own Gram is singular --
        // and the identification rule below deliberately tolerates such short units,
        // which is exactly why prelimGlobal uses pinv. buildDiagX runs first, so without
        // this the routine would hard-error before prelimGlobal is ever reached
        X_block_vec = buildDiagX(X_tilde, y_tilde, N, i_index, arma::regspace<arma::uvec>(1, N), p_global > 0 || p_ind > 0, parallel);
        X_block = std::get<0>(X_block_vec);
        XtX = std::get<1>(X_block_vec);
        beta = std::get<2>(X_block_vec);
        Xty = X_block.t() * y_tilde;
    }

    //------------------------------//
    // Global block                 //
    //------------------------------//

    std::vector<arma::uword> T_i;
    std::vector<arma::uvec> rows = unitRows(i_index, N);
    // psi is concentrated out FIRST, so every Gram the global Schur consumes is already the
    // M-weighted one. P_W is empty: the static routines carry no curvature penalty
    IndCache ic = buildIndCache(X_tilde, Q_tilde, W_tilde, y_tilde, W_ind, N, rows, arma::mat());
    GlobalCache gc = buildGlobalCache(X_tilde, Q_tilde, y_tilde, Q, N, rows, arma::mat(), ic, T_i);
    bool spj_feasible = bias_correc;
    if (gc.active)
    {
        // regspace(1, N): the ADMM stage has free beta_i, so the unit-wise partition is the
        // exact condition here, and it is conservative for the post-Lasso stage.
        // J = 1, p_ind_tv = 0: no spline basis, so no direction can ever be benign and a
        // within-unit-constant individual regressor is rejected outright -- correct here,
        // because statically it IS the fixed effect
        checkIndIdentification(gc, ic, T_i, arma::regspace<arma::uvec>(1, N), p, 1, 0,
                               ind_names, i_labels, /*groups_final=*/false, verbose);
        // J = 1, p_global_tv = 0: no spline basis, so no direction can ever be benign
        checkGlobalIdentification(gc, T_i, arma::regspace<arma::uvec>(1, N), p, 1, 0, ic.q_ind, verbose);
        // The per-unit fit buildDiagX produces ignores Q entirely and is omitted-variable
        // biased whenever Q~ correlates with X~, which contaminates every adaptive weight
        // and hence the whole penalty path. Solve (beta, theta) jointly instead
        beta = prelimGlobal(gc, arma::mat(), N, p);
        // Decided ONCE, all-or-none across the grid: per-lambda skips would bias K_hat
        // upward, and Rcpp::warning is undefined behaviour from a worker thread
        if (bias_correc)
        {
            // regspace(1, N): groups_hat is lambda dependent, so the unit-wise partition is
            // the only lambda-free option here. It is the stronger condition, so passing it
            // guarantees the correction is safe at every lambda and every K_hat
            spj_feasible = spjGlobalFeasible(Q, W_ind, X, y, N, i_index, p, gc, ic,
                                             arma::regspace<arma::uvec>(1, N), verbose);
        }
    }
    // Pre-invert the predictor var-cov matrix. XtXLambda = X'X + varrho*L'L is
    // symmetric PD: X'X is PSD, varrho*L'L is PSD with kernel = (1_N ⊗ e_r) on
    // which X'X acts as sum_i X_i'X_i, PD whenever the design has full column
    // rank — the standard regression condition. Use Cholesky-based inversion;
    // fall back to general inv if it fails (rank-deficient design).
    arma::mat XtXLambda = arma::mat(XtX);
    addPairLaplacian(XtXLambda, N, p, varrho);
    arma::mat invXcov;
    if (ic.active)
    {
        // Concentrating psi out folds in here too, but the correction IS block diagonal:
        // W~ = blkdiag(W~_i), so M = blkdiag(M_i) and no row is mixed across units. Do NOT
        // copy the stacked-U shape of the global fold below -- that would manufacture
        // spurious -WtZ_i' A WtZ_j off-diagonal blocks and couple units the criterion does
        // not couple, the mirror image of Trap 1.
        for (unsigned int i = 0; i < N; i++)
        {
            const arma::uword s = static_cast<arma::uword>(i) * p;
            const arma::mat AW_Z = ic.A_i[i] * ic.WtZ_i[i];
            XtXLambda.submat(s, s, s + p - 1, s + p - 1) -= ic.WtZ_i[i].t() * AW_Z;
            Xty.subvec(s, s + p - 1) -= ic.WtZ_i[i].t() * (ic.A_i[i] * ic.Wty_i[i]);
        }
        XtXLambda = arma::symmatu(XtXLambda);
    }
    if (gc.q_star > 0)
    {
        // Profiling theta out adds exactly two rank-q* Schur corrections, both lambda-, a-
        // and v-free, so both fold into this pre-loop precomputation at zero per-iteration
        // cost. Statically P_Q = 0, so A_admm = A_post = pinv(Q~'Q~).
        // Factor A = L L' via the symmetric square root so the subtrahend U U' is exactly
        // PSD, and subtract in column chunks rather than forming U U' in one go
        arma::mat G(static_cast<arma::uword>(N) * p, gc.q_star);
        for (unsigned int i = 0; i < N; i++)
        {
            G.rows(static_cast<arma::uword>(i) * p, static_cast<arma::uword>(i + 1) * p - 1) = gc.G_i[i];
        }
        arma::vec ev;
        arma::mat evec;
        if (!arma::eig_sym(ev, evec, arma::symmatu(gc.A_admm)))
        {
            Rcpp::stop("Failed to factorise the global projection matrix");
        }
        ev.transform([](double v) { return v > 0.0 ? std::sqrt(v) : 0.0; });
        const arma::mat U = G * (evec * arma::diagmat(ev));
        const arma::uword step = 256;
        for (arma::uword j0 = 0; j0 < XtXLambda.n_cols; j0 += step)
        {
            const arma::uword j1 = std::min(j0 + step, XtXLambda.n_cols) - 1;
            XtXLambda.cols(j0, j1) -= U * U.rows(j0, j1).t();
        }
        XtXLambda = arma::symmatu(XtXLambda);
        Xty -= G * (gc.A_admm * gc.Qty);
    }
    if (gc.active)
    {
        // pinv, not inv_sympd: after either correction the system can sit close to
        // singular, and the inv fallback does not truncate small singular values
        invXcov = arma::pinv(XtXLambda);
    }
    else if (!arma::inv_sympd(invXcov, XtXLambda)) {
        invXcov = arma::inv(XtXLambda);
    }
    arma::vec invXcovY = invXcov * Xty;

    //------------------------------//
    // Initialize the algorithm     //
    //------------------------------//

    // Parameter differences
    arma::vec delta = pairDifferences(beta, N, p);
    // Lagrangian parameters
    arma::vec v_old(n, fill::zeros);
    // Compute the adaptive weights
    arma::vec omega = getOmega(delta, kappa, N, p);

    //------------------------------//
    // Run the algorithm            //
    //------------------------------//

    std::vector<AlgoResult> algo_results(lambda_vec.n_elem);
    std::vector<ICResult>   ic_results(lambda_vec.n_elem);
    const bool outer_par = parallel && lambda_vec.n_elem > 2;
    if (outer_par)
    {
        // Outer parallelism: dispatch one task per lambda. Inner parallelism
        // (getDelta, getAlpha, buildDiagX) is disabled inside the worker to
        // avoid nested RcppParallel dispatch contention.
        PagflLambdaWorker worker(
            y, y_tilde, X, X_tilde, invXcovY, invXcov,
            method, Z, Z_tilde, delta, omega, i_index, t_index,
            N, n, p, q, n_periods, bias_correc,
            lambda_vec, min_group_frac, max_iter, tol_convergence, tol_group,
            varrho, rho, !compact, gc, Q, spj_feasible, ic, W_ind, algo_results, ic_results);
        RcppParallel::parallelFor(0, lambda_vec.n_elem, worker);
        if (verbose) {
            for (unsigned int l = 0; l < lambda_vec.n_elem; l++) {
                Rcout << "Lambda " << l + 1 << "/" << lambda_vec.n_elem
                      << ": lambda=" << lambda_vec[l]
                      << " K_hat=" << algo_results[l].K_hat
                      << " IC=" << ic_results[l].IC
                      << " converged=" << algo_results[l].convergence_ind << "\n";
            }
        }
    }
    else
    {
        for (unsigned int l = 0; l < lambda_vec.n_elem; l++)
        {
          if (verbose) Rcout << "Lambda: " << lambda_vec[l] << " (" << l + 1 << "/" << lambda_vec.n_elem << ")" << "\n";
            // Estimate
            algo_results[l] = pagfl_algo(y, y_tilde, X, X_tilde, invXcovY, invXcov, method, Z, Z_tilde, delta, omega, v_old, i_index, t_index, N, n, p, q, n_periods, bias_correc, lambda_vec[l], min_group_frac, max_iter, tol_convergence, tol_group, varrho, parallel, verbose, gc, Q, spj_feasible, ic, W_ind);
            // Compute the Information criterion. fit_log = FALSE: pagfl uses the LEVEL form
            ic_results[l] = gc.active
                                ? ICGlobal(algo_results[l].K_hat, algo_results[l].alpha_hat, algo_results[l].groups_hat, y_tilde, X_tilde, rho, N, gc, algo_results[l].theta_hat, ic, algo_results[l].psi_hat, FALSE, !compact)
                                : IC(algo_results[l].K_hat, algo_results[l].alpha_hat, algo_results[l].groups_hat, y_tilde, X_tilde, rho, N, i_index, FALSE, !compact);
        }
    }
    if (compact) {
        arma::uword winner = lambda_vec.n_elem;
        for (arma::uword l = 0; l < lambda_vec.n_elem; ++l) {
            const double score = ic_results[l].IC;
            if (!std::isnan(score) && (winner == lambda_vec.n_elem || score < ic_results[winner].IC))
                winner = l;
        }
        if (winner < lambda_vec.n_elem)
            ic_results[winner] = gc.active
                ? ICGlobal(algo_results[winner].K_hat, algo_results[winner].alpha_hat,
                           algo_results[winner].groups_hat, y_tilde, X_tilde, rho, N,
                           gc, algo_results[winner].theta_hat, ic, algo_results[winner].psi_hat, false)
                : IC(algo_results[winner].K_hat, algo_results[winner].alpha_hat,
                     algo_results[winner].groups_hat, y_tilde, X_tilde, rho, N, i_index, false);
    }
    // Translate POD results to R objects (serial, R-API-safe)
    Rcpp::List lambdalist(lambda_vec.n_elem);
    for (unsigned int l = 0; l < lambda_vec.n_elem; l++)
    {
        Rcpp::List estimOutput = Rcpp::List::create(
            Rcpp::Named("alpha_hat") = algo_results[l].alpha_hat,
            Rcpp::Named("K_hat") = algo_results[l].K_hat,
            Rcpp::Named("groups_hat") = algo_results[l].groups_hat.t(),
            Rcpp::Named("iter") = algo_results[l].iter,
            Rcpp::Named("convergence") = algo_results[l].convergence_ind);
        Rcpp::List IC_list = Rcpp::List::create(
            Rcpp::Named("IC") = ic_results[l].IC,
            Rcpp::Named("fitted") = ic_results[l].fitted,
            Rcpp::Named("resid") = ic_results[l].resid,
            Rcpp::Named("msr") = ic_results[l].msr);
        lambdalist[l] = Rcpp::List::create(
            Rcpp::Named("estimOutput") = estimOutput,
            Rcpp::Named("IC") = IC_list,
            Rcpp::Named("theta_hat") = algo_results[l].theta_hat,
            Rcpp::Named("psi_hat") = algo_results[l].psi_hat.t(),
            Rcpp::Named("spj_applied") = spj_feasible);
    }
    return lambdalist;
}

// Assemble the individual-coefficient cache from an already within-transformed design.
// One psi_i per unit, so the block is block diagonal and every Gram here is a per-unit object.
// `W_raw` is only used for the column norms the all-zero-column rule compares against; pass the
// pre-within W. `P_W` is empty when there is no curvature penalty, and enters ONCE -- psi_i is
// a singleton group in both the ADMM and the post-Lasso stage, so unlike P_Q there is no N* to
// apply and a single A_i serves both.
IndCache buildIndCache(const arma::mat &Z_tilde, const arma::mat &Q_tilde,
                       const arma::mat &W_tilde, const arma::vec &y_tilde,
                       const arma::mat &W_raw, const unsigned int &N,
                       const std::vector<arma::uvec> &rows, const arma::mat &P_W)
{
    IndCache ic;
    ic.active = W_tilde.n_cols > 0;
    if (!ic.active)
    {
        return ic;
    }
    ic.q_ind = W_tilde.n_cols;
    ic.W_tilde = W_tilde;
    ic.P_W = P_W;
    ic.W_raw_norm_i.resize(N);
    ic.A_i.resize(N);
    ic.WtW_i.resize(N);
    ic.WtZ_i.resize(N);
    ic.WtQ_i.resize(N);
    ic.Wty_i.resize(N);
    for (unsigned int i = 0; i < N; i++)
    {
        const arma::mat Wi = W_tilde.rows(rows[i]);
        // Materialised once: W_raw.rows(uvec) is a subview_elem2, which has no .col()
        const arma::mat W_raw_i = W_raw.rows(rows[i]);
        ic.W_raw_norm_i[i].set_size(ic.q_ind);
        for (unsigned int j = 0; j < ic.q_ind; j++)
        {
            ic.W_raw_norm_i[i](j) = arma::norm(W_raw_i.col(j));
        }
        ic.WtW_i[i] = arma::symmatu(Wi.t() * Wi);
        ic.WtZ_i[i] = Wi.t() * Z_tilde.rows(rows[i]);
        ic.WtQ_i[i] = (Q_tilde.n_cols > 0) ? arma::mat(Wi.t() * Q_tilde.rows(rows[i]))
                                           : arma::mat(ic.q_ind, 0);
        ic.Wty_i[i] = Wi.t() * y_tilde.elem(rows[i]);
        // P_W once, never N*P_W: see the struct comment. The unpenalized WtW_i is kept
        // separately because identification and the jackknife must not see the ridge
        arma::mat S = ic.WtW_i[i];
        if (!ic.P_W.is_empty())
        {
            S += ic.P_W;
        }
        ic.A_i[i] = arma::pinv(arma::symmatu(S));
    }
    return ic;
}

// Assemble the global-coefficient cache from an already within-transformed design.
// Shared by every routine that supports a global block, and by each half panel of the
// split-panel jackknife -- one construction site, so the Gram conventions cannot drift.
// `Q_raw` is only used for the column norms the all-zero-column rule compares against;
// pass the pre-within Q. `P_Q` is empty when there is no curvature penalty.
//
// `ic` carries the individual block, concentrated out FIRST. Doing it here, rather than in
// the routine preambles, is what keeps the two blocks consistent: A_admm below is built
// from the CORRECTED QtQ, and a version that corrected only the ADMM system matrix would
// leave theta and pi solving different criteria, converging to a fixed point of neither.
GlobalCache buildGlobalCache(const arma::mat &Z_tilde, const arma::mat &Q_tilde,
                             const arma::vec &y_tilde, const arma::mat &Q_raw,
                             const unsigned int &N, const std::vector<arma::uvec> &rows,
                             const arma::mat &P_Q, const IndCache &ic,
                             std::vector<arma::uword> &T_i_out)
{
    GlobalCache gc;
    // UNIFIED ACTIVE FLAG. An ind-only model must still route through prelimGlobal,
    // getAlphaGlobal and ICGlobal: buildDiagX's per-unit fit ignores W~ entirely and is
    // omitted-variable biased whenever W~ correlates with Z~, which contaminates every
    // adaptive weight and hence the whole penalty path. Guard on `q_star > 0`, not on
    // `active`, wherever theta ITSELF is at stake. With neither block this stays false and
    // the legacy path runs byte-identical.
    gc.active = Q_tilde.n_cols > 0 || ic.active;
    T_i_out.assign(N, 0);
    if (!gc.active)
    {
        return gc;
    }
    gc.q_star = Q_tilde.n_cols;
    gc.Q_tilde = Q_tilde;
    gc.P_Q = P_Q;
    gc.QtQ = arma::symmatu(Q_tilde.t() * Q_tilde);
    gc.Qty = Q_tilde.t() * y_tilde;
    gc.Q_raw_norm.set_size(gc.q_star);
    for (unsigned int j = 0; j < gc.q_star; j++)
    {
        gc.Q_raw_norm(j) = arma::norm(Q_raw.col(j));
    }
    gc.rows = rows;
    gc.ZtZ_i.resize(N);
    gc.G_i.resize(N);
    gc.Zty_i.resize(N);
    if (ic.active)
    {
        gc.ZtZ_raw_i.resize(N);
    }
    // Accumulators for the individual correction to the global Grams. QtQ and Qty are
    // whole-panel crossproducts above; M = blkdiag(M_i) corrects them unit by unit
    arma::mat QtQ_corr(gc.q_star, gc.q_star, arma::fill::zeros);
    arma::vec Qty_corr(gc.q_star, arma::fill::zeros);
    for (unsigned int i = 0; i < N; i++)
    {
        const arma::mat Zi = Z_tilde.rows(gc.rows[i]);
        const arma::mat Qi = Q_tilde.rows(gc.rows[i]);
        gc.ZtZ_i[i] = Zi.t() * Zi;
        gc.G_i[i] = Zi.t() * Qi;
        gc.Zty_i[i] = Zi.t() * y_tilde.elem(gc.rows[i]);
        T_i_out[i] = gc.rows[i].n_elem;
        if (ic.active)
        {
            gc.ZtZ_raw_i[i] = gc.ZtZ_i[i];
            // Concentrate psi_i out FIRST. M_i = I - W~_i A_i W~_i' is symmetric but NOT
            // idempotent once P_W > 0: M_i^2 - M_i = -W~_i A_i P_W A_i W~_i'. So only the
            // ONE-SIDED Gram Z~_i'M_i Z~_i is valid; residualising W out of the data and
            // re-cross-multiplying would give Z~_i'M_i^2 Z~_i, too small by exactly
            // Z~_i'W~_i A_i P_W A_i W~_i'Z~_i -- silently, with no NaN, and identically zero
            // at lambda_smooth = 0 so an unpenalized suite cannot see it (Trap 2).
            const arma::mat AW_Z = ic.A_i[i] * ic.WtZ_i[i];
            gc.ZtZ_i[i] = arma::symmatu(gc.ZtZ_i[i] - ic.WtZ_i[i].t() * AW_Z);
            gc.Zty_i[i] -= ic.WtZ_i[i].t() * (ic.A_i[i] * ic.Wty_i[i]);
            if (gc.q_star > 0)
            {
                const arma::mat AW_Q = ic.A_i[i] * ic.WtQ_i[i];
                gc.G_i[i] -= ic.WtZ_i[i].t() * AW_Q;
                QtQ_corr += ic.WtQ_i[i].t() * AW_Q;
                Qty_corr += ic.WtQ_i[i].t() * (ic.A_i[i] * ic.Wty_i[i]);
            }
        }
    }
    if (ic.active && gc.q_star > 0)
    {
        gc.QtQ = arma::symmatu(gc.QtQ - QtQ_corr);
        gc.Qty -= Qty_corr;
    }
    // N*P_Q in the ADMM stage; the post-Lasso stage applies P_Q once, but never needs it
    // inverted on its own -- thetaGlobal assembles Sbar from the one-sided Gram directly,
    // which is the form that stays valid when M is not idempotent. Unused by the oracle
    // routines and by the jackknife halves, where P_Q is empty and this is pinv(Q~'Q~).
    arma::mat S_admm = gc.QtQ;
    if (!gc.P_Q.is_empty())
    {
        S_admm += static_cast<double>(N) * gc.P_Q;
    }
    gc.A_admm = arma::pinv(arma::symmatu(S_admm));
    return gc;
}

// Preliminary joint (pi, theta) estimates with a global block (Sec. 7.1).
// FWL on the cached Grams. Never residualise and re-cross-multiply: M is a ridge
// smoother, not a projector, once lambda_smooth > 0 (Trap 2), so only the one-sided
// Gram form is valid. The unit-wise fit that buildDiagX produces ignores Q entirely
// and is omitted-variable biased whenever Q~ correlates with Z~, which contaminates
// every adaptive weight and hence the whole penalty path.
arma::vec prelimGlobal(const GlobalCache &gc, const arma::mat &penalty_mat,
                       const unsigned int &N, const unsigned int &p_star,
                       arma::vec *theta_out)
{
    const bool penalized = penalty_mat.n_elem > 0;
    arma::mat S = gc.QtQ;
    if (gc.P_Q.n_elem > 0)
    {
        S += static_cast<double>(N) * gc.P_Q; // N*P_Q in the ADMM stage (decision 2)
    }
    arma::vec rhs = gc.Qty;
    std::vector<arma::mat> Dinv(N);
    for (unsigned int i = 0; i < N; i++)
    {
        arma::mat D = gc.ZtZ_i[i];
        if (penalized)
        {
            D += penalty_mat;
        }
        Dinv[i] = arma::pinv(D);
        S -= gc.G_i[i].t() * Dinv[i] * gc.G_i[i];
        rhs -= gc.G_i[i].t() * (Dinv[i] * gc.Zty_i[i]);
    }
    arma::vec theta = globalInverse(gc, S) * rhs;
    arma::vec pi(static_cast<arma::uword>(N) * p_star);
    for (unsigned int i = 0; i < N; i++)
    {
        const arma::uword s = static_cast<arma::uword>(i) * p_star;
        pi.subvec(s, s + p_star - 1) = Dinv[i] * (gc.Zty_i[i] - gc.G_i[i] * theta);
    }
    if (theta_out != nullptr)
    {
        *theta_out = theta;
    }
    return pi;
}

// Identification guardrails (Sec. 8). Runs ONCE in the serial preamble of every routine:
// Rcpp::stop from an RcppParallel worker thread is undefined behaviour, and the exact
// condition involves the UNPENALISED Schur complement, which does not depend on lambda.
//
// `groups` selects the partition the estimator actually solves over. The latent-group
// routines pass regspace(1, N) -- each unit its own group -- which reproduces the previous
// unit-wise behaviour exactly (ZZk = ZtZ_i, Gbar_k = G_i, |G_k| = 1) and is the exact
// condition for their ADMM stage. The oracle routines pass the known grouping, because
// they only ever solve K group-block systems: colspan(Zbar) is a subspace of colspan(Z),
// so Q~'M_Zbar Q~ >= Q~'M_Z Q~ and the unit-wise test would hard-error legitimate models.
//
// A null direction of S_0 is BENIGN only when it has the shape e_b (x) 1_J on a
// time-varying global block and vanishes on the time-constant tail. A clamped B-spline
// basis is a partition of unity, so B*1_J = 1_T; such a direction is an unidentified LEVEL
// of one coefficient function, which the fixed effects legitimately absorb and which
// fuse_time_output centres away. `J` and `p_global_tv` describe that block structure.
//
// This must be a PER-DIRECTION test, not a per-model flag. A flag that opens the branch
// whenever any global TV regressor is present also lets through (i) directions mixing two
// distinct global TV regressors and (ii) directions living entirely in the time-constant
// global block, where there is no shape/level split at all and a NUMBER, not a curve, is
// reported. Unidentified shapes and time-constant coefficients remain errors.
// Statically J*p_global_tv = 0, so the tail test covers the whole direction and nothing is
// ever benign -- which is the correct static behaviour.
//
// The null directions of S_0 are tested directly rather than via rcond on the
// orthogonal complement of a per-regressor benign span: rcond is scale invariant, so a
// numerically zero S_0 is tested as noise over noise, and a benign direction spanning
// two global blocks (w2 = w1 + c_i) is invisible to per-regressor detection and would
// hard-error a legitimate model.
void checkGlobalIdentification(GlobalCache &gc, const std::vector<arma::uword> &T_i,
                               const arma::uvec &groups, const unsigned int &p_star,
                               const unsigned int &J, const unsigned int &p_global_tv,
                               const unsigned int &q_ind, const bool &verbose)
{
    const unsigned int q_star = gc.q_star;
    if (q_star == 0)
    {
        return; // ind-only model: nothing global to identify
    }
    // With an individual block active, gc.QtQ is the CONCENTRATED Gram Q~'M Q~ while
    // gc.Q_tilde is still raw. Every quantity below must be read off the metric the
    // estimator actually solves in, or a global direction that the individual coefficients
    // reproduce unit by unit makes S_0 singular while the raw norm stays O(1) -- right
    // verdict, wrong diagnosis, and the mirror case misclassifies a benign direction.
    // Identical to the raw quantity when q_ind == 0, so the existing path is untouched
    const bool ic_active = q_ind > 0;
    if (groups.n_elem != T_i.size() || groups.n_elem != gc.ZtZ_i.size())
    {
        Rcpp::stop("Internal error: the group vector, the per-unit period counts and the global cache disagree on N");
    }
    // groups(i) - 1 on an arma::uword underflows for a 0 label. Unreachable from R, which
    // always passes as.integer(factor(groups)), but these routines are Rcpp::export-ed
    if (groups.min() < 1)
    {
        Rcpp::stop("Internal error: group labels must be 1-based");
    }

    // Every threshold below is applied at UNIT COLUMN SCALE. An aggregate reference such
    // as ||Q~||_F or ||Q~'Q~||_inf is dominated by whichever global regressor happens to
    // carry the largest units, which both rejects a healthy block (its genuine
    // eigenvalues fall under the aggregate threshold) and hides an absorbed direction
    // (its ||Q~ a|| falls under the aggregate tolerance). Only the units of a regressor
    // would decide, which must not affect identification at all.
    arma::vec cn(q_star);
    for (unsigned int j = 0; j < q_star; j++)
    {
        cn(j) = ic_active ? std::sqrt(std::max(gc.QtQ(j, j), 0.0))
                          : arma::norm(gc.Q_tilde.col(j));
    }

    // A column the within transform annihilates carries no information at all. Compared
    // against its OWN pre-transform norm, so the test is meaningful even when this is
    // the only global regressor.
    for (unsigned int j = 0; j < q_star; j++)
    {
        const double raw = (gc.Q_raw_norm.n_elem == q_star) ? gc.Q_raw_norm(j) : 0.0;
        if (cn(j) <= 1e-10 * std::max(raw, arma::datum::eps))
        {
            Rcpp::stop("A `global_coef` regressor is collinear with the individual fixed effects: its within-transformed column is zero, so it carries no information about the global coefficient");
        }
    }

    // Degrees of freedom, group-wise. The fixed effects stay per UNIT (hence -|G_k|) while
    // the coefficient block is per GROUP (hence -p* once per group). M_Zbar annihilates a
    // group whose own p* coefficients already saturate it, so such a group carries ZERO
    // information about theta -- the group-wise form of the per-unit remark this replaces.
    // At K = N each term collapses to max(T_i - 1 - p*, 0), the previous rule exactly.
    //
    // Necessary, never sufficient: the S_0 eigen loop below is the real gate. It is also
    // conservative by one per group per within-time-invariant grouped TV regressor (a
    // grouped intercept), because B*1_J = 1_T makes Zbar~_k rank deficient by construction;
    // that slack is inherited from the unit-wise version, where it was one per unit.
    const double surplus = globalSurplus(T_i, groups, p_star, q_ind);
    if (surplus < static_cast<double>(q_star))
    {
        Rcpp::stop("Not enough degrees of freedom to identify the global coefficients: sum_k max(sum_{i in G_k} (T_i - 1 - q_ind) - p*, 0) = %d but the global block needs %d. Shorten the global specification, reduce the number of interior knots `M`, or use a longer panel.",
                   static_cast<int>(surplus), static_cast<int>(q_star));
    }
    if (surplus < 2.0 * static_cast<double>(q_star) && verbose)
    {
        Rcpp::warning("The global coefficients are thinly identified: sum_k max(sum_{i in G_k} (T_i - 1 - q_ind) - p*, 0) = %d against a global block of dimension %d.",
                      static_cast<int>(surplus), static_cast<int>(q_star));
    }

    // Empty groups (possible only if a caller passes non-consecutive labels) contribute a
    // zero block and are harmless here
    arma::mat S0 = globalSchur(gc, groups, p_star);

    // Equilibrate: D scales every column of Q~ to unit norm, so the eigenvalue cut and
    // the benign test below are invariant to the units each regressor is measured in.
    const arma::mat D = arma::diagmat(1.0 / cn);
    const arma::mat S0s = arma::symmatu(D * S0 * D);

    arma::vec ev;
    arma::mat evec;
    if (!arma::eig_sym(ev, evec, S0s))
    {
        Rcpp::stop("Failed to decompose the global identification matrix");
    }
    const double scale = std::max(arma::norm(D * gc.QtQ * D, "inf"), arma::datum::eps);
    const double null_tol = 1e-16 * q_star + 64.0 * arma::datum::eps * scale * q_star;
    arma::mat gauges(q_star, 0);
    for (arma::uword j = 0; j < ev.n_elem; j++)
    {
        if (ev(j) >= 1e-10 * scale)
        {
            continue; // not a null direction
        }
        // evec is orthonormal in the scaled coordinates, and Q~ D has unit-norm columns,
        // so this norm is O(1) for a genuinely absorbed direction and ~0 for a benign one.
        // Two DISTINCT failures, so two messages: the absorbed case is about the grouped
        // block soaking up the direction, the other is plain collinearity among the globals
        const arma::vec dir = D * evec.col(j);
        // Concentration subtracts Grams: taking sqrt of its roundoff magnifies eps to
        // sqrt(eps). Compare squared information with a Gram-scale rounding bound.
        const double dir_squared = ic_active
            ? std::abs(arma::dot(dir, gc.QtQ * dir))
            : std::pow(arma::norm(gc.Q_tilde * dir), 2);
        if (dir_squared > (ic_active ? null_tol : 1e-16 * q_star))
        {
            Rcpp::stop("The global coefficients are not identified: a direction of the global block is absorbed by the coefficients that vary across groups. The most common cause is a global time-varying regressor that every group can reproduce with its own coefficients, for example a global intercept or trend alongside a grouped intercept.");
        }
        // Is this direction of the benign e_b (x) 1_J form? It must vanish on the
        // time-constant tail and be constant within every time-varying block
        const double tol_dir = 1e-8 * std::max(arma::norm(dir), arma::datum::eps);
        const arma::uword n_tv = static_cast<arma::uword>(J) * p_global_tv;
        bool benign = true;
        if (q_star > n_tv && arma::norm(dir.tail(q_star - n_tv)) > tol_dir)
        {
            benign = false;
        }
        for (arma::uword b = 0; benign && b < n_tv; b += J)
        {
            const arma::vec blk = dir.subvec(b, b + J - 1);
            if (arma::norm(blk - arma::mean(blk)) > tol_dir)
            {
                benign = false;
            }
        }
        if (!benign)
        {
            Rcpp::stop("The `global_coef` regressors are exactly collinear after the within transformation: only a linear combination of their coefficients is identified, not the individual coefficients. Drop one of them.");
        }
        // Retain only the exact constant-block part, never the eigensolver's tiny shape
        // components. A mixed gauge constrains one combination, not every block's level.
        arma::vec gauge(q_star, arma::fill::zeros);
        for (arma::uword b = 0; b < n_tv; b += J)
            gauge.subvec(b, b + J - 1).fill(arma::mean(dir.subvec(b, b + J - 1)));
        const double scaled_norm = arma::norm(cn % gauge);
        if (scaled_norm == 0.0)
            Rcpp::stop("Failed to isolate the global constant-level null direction");
        gauge /= scaled_norm;
        const double null_size = ic_active
            ? std::abs(arma::dot(gauge, gc.QtQ * gauge))
            : std::pow(arma::norm(gc.Q_tilde * gauge), 2);
        if (null_size > (ic_active ? null_tol : 1e-16 * q_star))
            Rcpp::stop("The global null direction is not an unidentified constant level");
        gauges = arma::join_rows(gauges, gauge / arma::norm(gauge));
    }
    if (gauges.n_cols > 0)
    {
        arma::mat basis, triangular;
        if (!arma::qr(basis, triangular, gauges) ||
            arma::min(arma::abs(triangular.diag())) <= 64.0 * arma::datum::eps)
            Rcpp::stop("Failed to separate the global constant-level null directions");
        gc.contrasts = basis.cols(gauges.n_cols, q_star - 1);
        arma::mat S_admm = gc.QtQ;
        if (!gc.P_Q.is_empty()) S_admm += static_cast<double>(T_i.size()) * gc.P_Q;
        gc.A_admm = globalInverse(gc, S_admm);
    }
}

// Column j of the individual block back to the regressor that produced it. The layout is
// [w_1 (x) b', ..., w_p5 (x) b', X_ind_const], so the time-varying blocks come first,
// J columns each, and the time-constant tail last.
std::string indColName(const Rcpp::CharacterVector &ind_names, const arma::uword &j,
                       const unsigned int &J, const unsigned int &p_ind_tv)
{
    const arma::uword n_tv = static_cast<arma::uword>(J) * p_ind_tv;
    const R_xlen_t k = (j < n_tv) ? static_cast<R_xlen_t>(j / J)
                                  : static_cast<R_xlen_t>(p_ind_tv + (j - n_tv));
    if (k < 0 || k >= ind_names.size())
    {
        return "<unknown>";
    }
    return Rcpp::as<std::string>(ind_names[k]);
}

// Comma-separated list of at most `cap` labels, with a trailing count when truncated.
// Naming every offending unit is unusable on a large panel; naming none is unactionable.
std::string labelList(const Rcpp::CharacterVector &labels, const std::vector<arma::uword> &idx,
                      const std::size_t cap = 5)
{
    std::string out;
    const std::size_t shown = std::min(cap, idx.size());
    for (std::size_t k = 0; k < shown; k++)
    {
        if (k > 0)
        {
            out += ", ";
        }
        out += (static_cast<R_xlen_t>(idx[k]) < labels.size())
                   ? Rcpp::as<std::string>(labels[idx[k]])
                   : std::to_string(idx[k] + 1);
    }
    if (idx.size() > shown)
    {
        out += ", ... (" + std::to_string(idx.size()) + " units in total)";
    }
    return out;
}

// Identification guardrails for the individual block. Runs ONCE in the serial preamble,
// like its global sibling, and for the same reason: Rcpp::stop from a worker thread is
// undefined behaviour and the condition is lambda-free.
//
// The individual block is identified from unit i's OWN observations alone, so every test
// here is per unit -- the single biggest practical difference from `global_coef`, where a
// short unit is carried by the rest of the panel. Tests run on the UNPENALIZED W~_i'W~_i:
// the ridge would otherwise rescue a genuinely unidentified direction and pinv would return
// min-norm garbage presented as an estimate.
//
// A null direction is BENIGN under exactly the same rule as the global block: shape
// e_b (x) 1_J on a time-varying block, vanishing on the time-constant tail. A clamped
// B-spline basis is a partition of unity, so B*1_J = 1_T and such a direction is an
// unidentified LEVEL of beta_i,b(v) that unit i's own fixed effect absorbs -- this is what
// makes an idiosyncratic (unit-specific) time-varying intercept a legitimate specification.
// fuse_time_output centres those curves. Statically J*p_ind_tv = 0, so the tail test covers
// the whole direction, nothing is ever benign, and a within-unit-constant regressor is
// rejected outright -- which is correct: there it is the fixed effect itself.
void checkIndIdentification(const GlobalCache &gc, const IndCache &ic,
                            const std::vector<arma::uword> &T_i, const arma::uvec &groups,
                            const unsigned int &p_star, const unsigned int &J,
                            const unsigned int &p_ind_tv,
                            const Rcpp::CharacterVector &ind_names,
                            const Rcpp::CharacterVector &i_labels,
                            const bool &groups_final, const bool &verbose)
{
    if (!ic.active)
    {
        return;
    }
    const unsigned int N = static_cast<unsigned int>(ic.WtW_i.size());
    const arma::uword q_ind = ic.q_ind;
    if (T_i.size() != N || groups.n_elem != N)
    {
        Rcpp::stop("Internal error: the per-unit period counts and the individual cache disagree on N");
    }

    // (1) Degrees of freedom, per unit. -1 for the unit's own fixed effect. STRICT: at
    // T_i - 1 == q_ind the individual block spans the whole demeaned space of unit i, so
    // M_i = 0 and the unit contributes nothing at all to alpha or theta -- silently.
    //
    // p* is deliberately NOT charged here. The grouped block is group-shared in the
    // post-Lasso stage and regularized by the fusion penalty in the ADMM stage, so a unit
    // shorter than p* is carried by the rest of its group; charging it per unit would
    // hard-reject full-rank designs, and would impose on the oracle routines a rule they
    // never had without `ind_coef`. The grouped block's own condition is the group-wise
    // one, tested by globalSurplus and by (3) below.
    std::vector<arma::uword> short_units;
    for (unsigned int i = 0; i < N; i++)
    {
        if (static_cast<double>(T_i[i]) - 1.0 <= static_cast<double>(q_ind))
        {
            short_units.push_back(i);
        }
    }
    if (!short_units.empty())
    {
        Rcpp::stop("Not enough observations to identify the individual coefficients for unit(s) %s: each unit needs more than %d periods of its own, and `ind_coef` is estimated from that unit alone. Shorten the individual specification, reduce the number of interior knots `M`, or use a longer panel.",
                   labelList(i_labels, short_units).c_str(), static_cast<int>(q_ind));
    }

    // (2) Per-unit rank of the individual block itself
    std::vector<arma::uword> level_units; // collected, so the warning fires ONCE
    for (unsigned int i = 0; i < N; i++)
    {
        arma::vec cn(q_ind);
        for (arma::uword j = 0; j < q_ind; j++)
        {
            cn(j) = std::sqrt(std::max(ic.WtW_i[i](j, j), 0.0));
        }
        // A column the within transform annihilates carries no information about beta_i at
        // all -- not even a shape. Compared against its OWN pre-transform norm within this
        // unit, so the test is meaningful even when this is the only individual regressor
        for (arma::uword j = 0; j < q_ind; j++)
        {
            const double raw = ic.W_raw_norm_i[i](j);
            if (cn(j) <= 1e-10 * std::max(raw, arma::datum::eps))
            {
                std::vector<arma::uword> one(1, i);
                Rcpp::stop("`ind_coef` regressor `%s` carries no information for unit(s) %s: its within-transformed column is zero for that unit, so the individual coefficient is not identified. Drop it, or move it to `global_coef`.",
                           indColName(ind_names, j, J, p_ind_tv).c_str(),
                           labelList(i_labels, one).c_str());
            }
        }
        // Equilibrate so the eigenvalue cut and the benign test are invariant to the units
        // each regressor is measured in
        const arma::mat D = arma::diagmat(1.0 / cn);
        const arma::mat Ws = arma::symmatu(D * ic.WtW_i[i] * D);
        arma::vec ev;
        arma::mat evec;
        if (!arma::eig_sym(ev, evec, Ws))
        {
            Rcpp::stop("Failed to decompose the individual identification matrix");
        }
        const double scale = std::max(arma::norm(Ws, "inf"), arma::datum::eps);
        for (arma::uword j = 0; j < ev.n_elem; j++)
        {
            if (ev(j) >= 1e-10 * scale)
            {
                continue; // not a null direction
            }
            const arma::vec dir = D * evec.col(j);
            const double tol_dir = 1e-8 * std::max(arma::norm(dir), arma::datum::eps);
            const arma::uword n_tv = static_cast<arma::uword>(J) * p_ind_tv;
            bool benign = true;
            unsigned int live_blocks = 0;
            if (q_ind > n_tv && arma::norm(dir.tail(q_ind - n_tv)) > tol_dir)
            {
                benign = false;
            }
            for (arma::uword b = 0; benign && b < n_tv; b += J)
            {
                const arma::vec blk = dir.subvec(b, b + J - 1);
                if (arma::norm(blk - arma::mean(blk)) > tol_dir)
                {
                    benign = false;
                }
                else if (arma::norm(blk) > tol_dir)
                {
                    live_blocks++;
                }
            }
            if (!benign)
            {
                std::vector<arma::uword> one(1, i);
                Rcpp::stop("The `ind_coef` regressors are exactly collinear within unit(s) %s: only a linear combination of their individual coefficients is identified there, not the individual coefficients. Drop one of them.",
                           labelList(i_labels, one).c_str());
            }
            // Benign: the direction shifts only LEVELS, which unit i's own fixed effect
            // absorbs, so the FIT is unaffected and pinv is safe. With ONE live block that
            // is the idiosyncratic-intercept case and fuse_time_output centres the curve.
            // Spanning SEVERAL blocks, the offsetting levels are shared between curves and
            // no per-curve centring convention applies, so the reported levels are the
            // min-norm choice rather than an estimate -- say so instead of staying silent
            if (live_blocks > 1 &&
                (level_units.empty() || level_units.back() != static_cast<arma::uword>(i)))
            {
                level_units.push_back(i);
            }
        }
    }
    if (!level_units.empty() && verbose)
    {
        Rcpp::warning("The LEVELS of several `ind_coef` coefficient functions are jointly unidentified for unit(s) %s, because a linear combination of those regressors is time-invariant within the unit. The fit and the curve shapes are unaffected, but the reported levels are arbitrary.",
                      labelList(i_labels, level_units).c_str());
    }

    // (3) The guard that makes the benign branch safe. Concentrating psi out leaves the
    // grouped block with Z~'M Z~; a benign individual direction costs unit i J-1 free
    // parameters, and those can swallow a GROUPED time-varying coefficient whole -- an
    // idiosyncratic intercept alongside a grouped intercept is the canonical case.
    //
    // The test is a NULLITY COMPARISON, not an absolute rank test, because the grouped
    // block is routinely rank deficient on its own: a clamped B-spline basis is a
    // partition of unity, so B*1_J = 1_T and a grouped time-varying intercept is exactly
    // singular in the 1_J direction with or without `ind_coef` -- a benign, supported
    // level non-identification that fuse_time_output centres away. An absolute test would
    // reject the DEFAULT time-varying specification. Comparing the corrected nullity with
    // the uncorrected one tests exactly the claim the error message makes: that the
    // individual block absorbed a direction the grouped block otherwise had.
    //
    // The severity depends on whether `groups` is the partition the estimator will really
    // solve over. The oracle routines pass the KNOWN grouping, so a degraded group block
    // is exactly the system they are about to invert: hard error. The latent routines pass
    // regspace(1, N), which is only a proxy -- their ADMM stage is regularized by the
    // fusion penalty and their post-Lasso stage aggregates units into groups, so one unit
    // whose own corrected Gram degrades is routinely fine. There it warns, and only the
    // POOLED comparison, which no grouping can repair, is fatal.
    const unsigned int K = arma::max(groups);
    std::vector<arma::mat> ZZk(K, arma::mat(p_star, p_star, arma::fill::zeros));
    std::vector<arma::mat> ZZk_raw(K, arma::mat(p_star, p_star, arma::fill::zeros));
    std::vector<unsigned int> n_k(K, 0);
    arma::mat ZZ_pool(p_star, p_star, arma::fill::zeros);
    arma::mat ZZ_pool_raw(p_star, p_star, arma::fill::zeros);
    for (unsigned int i = 0; i < N; i++)
    {
        const unsigned int k = groups(i) - 1;
        ZZk[k] += gc.ZtZ_i[i];
        ZZk_raw[k] += gc.ZtZ_raw_i[i];
        n_k[k]++;
        ZZ_pool += gc.ZtZ_i[i];
        ZZ_pool_raw += gc.ZtZ_raw_i[i];
    }

    // Use the original Gram's column norms and scale for both rank tests. Scaling a
    // cancelled Gram by its own rounding error can make it appear full rank.
    auto nullity = [&](const arma::mat &G, const arma::mat &G_raw) {
        arma::vec dg = G_raw.diag();
        if (dg.n_elem == 0)
        {
            return static_cast<arma::uword>(0);
        }
        arma::vec cn = arma::sqrt(arma::clamp(dg, arma::datum::eps, arma::datum::inf));
        const arma::mat Ds = arma::diagmat(1.0 / cn);
        const arma::mat Gs = arma::symmatu(Ds * G * Ds);
        arma::vec ev;
        if (!arma::eig_sym(ev, Gs))
        {
            Rcpp::stop("Failed to decompose the grouped identification matrix");
        }
        const double scale = std::max(arma::norm(Ds * G_raw * Ds, "inf"), arma::datum::eps);
        return arma::uword(arma::accu(ev < 1e-10 * scale));
    };

    if (nullity(ZZ_pool, ZZ_pool_raw) > nullity(ZZ_pool_raw, ZZ_pool_raw))
    {
        Rcpp::stop("The group-specific coefficients are not identified once the individual coefficients are concentrated out: the `ind_coef` block absorbs a direction of the grouped block for the panel as a whole, which no grouping can repair. The most common cause is an idiosyncratic intercept or trend alongside a grouped regressor that is time-invariant within units -- keep one of the two.");
    }
    bool thin = false;
    for (unsigned int k = 0; k < K; k++)
    {
        if (n_k[k] == 0)
        {
            continue; // empty group, possible only with non-consecutive labels
        }
        if (nullity(ZZk[k], ZZk_raw[k]) > nullity(ZZk_raw[k], ZZk_raw[k]))
        {
            if (groups_final)
            {
                Rcpp::stop("The group-specific coefficients are not identified once the individual coefficients are concentrated out: the `ind_coef` block absorbs a direction of the grouped block within a group. The most common cause is an idiosyncratic intercept or trend alongside a grouped regressor that is time-invariant within units -- keep one of the two.");
            }
            thin = true;
        }
    }
    if (thin && verbose)
    {
        Rcpp::warning("The grouped block is thinly identified for at least one cross-sectional unit once the individual coefficients are concentrated out. The estimated group structure carries little information from those units.");
    }
}

// psi_i = A_i (W~_i'y~_i - W~_i'Z~_i alpha_{g(i)} - W~_i'Q~_i theta). Every piece is cached,
// so the raw W~_i is never touched. Column i of the result is unit i, matching gc.rows.
arma::mat recoverPsi(const IndCache &ic, const GlobalCache &gc, const arma::mat &alpha,
                     const arma::uvec &groups, const arma::vec &theta, const unsigned int &N)
{
    if (!ic.active)
    {
        return arma::mat();
    }
    arma::mat psi(ic.q_ind, N);
    for (unsigned int i = 0; i < N; i++)
    {
        arma::vec rhs = ic.Wty_i[i] - ic.WtZ_i[i] * alpha.row(groups(i) - 1).t();
        if (gc.q_star > 0)
        {
            rhs -= ic.WtQ_i[i] * theta;
        }
        psi.col(i) = ic.A_i[i] * rhs;
    }
    return psi;
}

// Post-Lasso theta given a grouping (Sec. 7.4), aggregated from the cache. Optionally
// hands back the pieces jointEdf needs, so group systems are not recomputed.
// P_Q enters ONCE here, against N*P_Q in the ADMM stage: a fused group of cardinality
// |G_k| accumulates the per-unit penalty inside the ADMM, whereas the post-Lasso applies
// it once per group. The global block is the always-fused group of cardinality N.
arma::vec thetaGlobal(const GlobalCache &gc, const arma::mat &penalty_mat,
                      const arma::uvec &groups, const unsigned int &N,
                      arma::mat *Sbar_out = nullptr,
                      std::vector<arma::mat> *Dbi_out = nullptr,
                      std::vector<arma::mat> *Gbar_out = nullptr,
                      std::vector<arma::mat> *ZZk_out = nullptr,
                      std::vector<arma::vec> *Zyb_out = nullptr)
{
    const bool penalized = penalty_mat.n_elem > 0;
    const unsigned int K = arma::max(groups);
    const arma::uword ps = gc.ZtZ_i[0].n_rows;
    std::vector<arma::mat> ZZk(K, arma::mat(ps, ps, arma::fill::zeros));
    std::vector<arma::mat> Gbar(K, arma::mat(ps, gc.q_star, arma::fill::zeros));
    std::vector<arma::vec> Zyb(K, arma::vec(ps, arma::fill::zeros));
    for (unsigned int i = 0; i < N; i++)
    {
        const unsigned int k = groups(i) - 1;
        ZZk[k] += gc.ZtZ_i[i];
        Gbar[k] += gc.G_i[i];
        Zyb[k] += gc.Zty_i[i];
    }
    arma::mat Sbar = gc.QtQ;
    if (penalized)
    {
        Sbar += gc.P_Q;
    }
    arma::vec rhs = gc.Qty;
    std::vector<arma::mat> Dbi(K);
    for (unsigned int k = 0; k < K; k++)
    {
        arma::mat D = ZZk[k];
        if (penalized)
        {
            D += penalty_mat;
        }
        Dbi[k] = arma::pinv(D);
        Sbar -= Gbar[k].t() * Dbi[k] * Gbar[k];
        rhs -= Gbar[k].t() * (Dbi[k] * Zyb[k]);
    }
    Sbar = arma::symmatu(Sbar);
    if (Sbar_out != nullptr) *Sbar_out = Sbar;
    if (Dbi_out != nullptr) *Dbi_out = Dbi;
    if (Gbar_out != nullptr) *Gbar_out = Gbar;
    if (ZZk_out != nullptr) *ZZk_out = ZZk;
    if (Zyb_out != nullptr) *Zyb_out = Zyb;
    // q* == 0 (an ind-only model) leaves Sbar 0x0 and rhs empty; pinv of a 0x0 matrix is
    // 0x0 and the product is the empty vector, which is exactly the right theta
    return globalInverse(gc, Sbar) * rhs;
}

// Additive joint smoother contributions: individual first, then grouped, then global.
// Residual crossproducts supply M^2 for EDF; coefficient solves still use one-sided M.
void jointEdf(const arma::mat &X, const GlobalCache &gc, const IndCache &ic,
              const arma::uvec &groups, const arma::mat &Sbar,
              const std::vector<arma::mat> &Dbi, const std::vector<arma::mat> &Gbar,
              arma::vec *edf_out, double *edf_global_out, arma::vec *edf_ind_out)
{
    if (edf_out != nullptr) edf_out->zeros(Dbi.size());
    if (edf_ind_out != nullptr && ic.active) edf_ind_out->set_size(groups.n_elem);
    arma::mat V(gc.q_star, gc.q_star, arma::fill::zeros);
    for (arma::uword i = 0; i < groups.n_elem; i++)
    {
        const arma::uword k = groups(i) - 1;
        arma::mat MZ = X.rows(gc.rows[i]);
        arma::mat MQ = gc.Q_tilde.rows(gc.rows[i]);
        if (ic.active)
        {
            const arma::mat Wi = ic.W_tilde.rows(gc.rows[i]);
            MZ -= Wi * (ic.A_i[i] * ic.WtZ_i[i]);
            MQ -= Wi * (ic.A_i[i] * ic.WtQ_i[i]);
            if (edf_ind_out != nullptr)
                (*edf_ind_out)(i) = arma::trace(ic.A_i[i] * ic.WtW_i[i]);
        }
        if (edf_out != nullptr)
            (*edf_out)(k) += arma::trace(Dbi[k] * (MZ.t() * MZ));
        if (edf_global_out != nullptr && gc.q_star > 0)
        {
            const arma::mat RQ = MQ - MZ * (Dbi[k] * Gbar[k]);
            V += RQ.t() * RQ;
        }
    }
    if (edf_global_out != nullptr)
        *edf_global_out = arma::trace(globalInverse(gc, Sbar) * V);
}

// Sibling of getSSQ (:1177 keeps its float accumulator, byte-identical). Residuals
// carry the global fit, and the accumulator is double.
double getSSQGlobal(const arma::vec &y, const arma::mat &X, const arma::mat &alpha,
                    const arma::uvec &groups, const unsigned int &N,
                    const GlobalCache &gc, const arma::vec &theta,
                    const IndCache &ic, const arma::mat &psi, const arma::mat &penalty)
{
    double ssq_sum = 0.0;
    for (unsigned int i = 0; i < N; i++)
    {
        const arma::uvec &r = gc.rows[i];
        arma::vec res = y.elem(r) - X.rows(r) * alpha.row(groups(i) - 1).t();
        if (gc.q_star > 0)
        {
            res -= gc.Q_tilde.rows(r) * theta;
        }
        // Assembled explicitly from psi, never from the concentrated criterion value:
        // sum_i e_i'M_i e_i equals SSR + sum_i psi_i'P_W psi_i, which silently reports the
        // penalized residual sum and coincides with SSR only at lambda_smooth = 0
        if (ic.active)
        {
            res -= ic.W_tilde.rows(r) * psi.col(i);
        }
        ssq_sum += arma::accu(arma::square(res));
    }
    // The estimator minimises SSR PLUS the curvature penalties, so ranking merge candidates
    // by SSR alone compares them under a different objective than the one being solved.
    // Every term here is candidate-VARYING -- alpha is refitted, theta is re-solved, and psi
    // is re-solved through alpha_{g(i)} -- and merge decisions are near-ties by
    // construction, so omitting them can flip an assignment. All three vanish when the
    // corresponding penalty is empty, which is every static call.
    if (penalty.n_elem > 0)
    {
        for (arma::uword k = 0; k < alpha.n_rows; k++)
        {
            const arma::vec a = alpha.row(k).t();
            ssq_sum += arma::dot(a, penalty * a);
        }
    }
    if (gc.P_Q.n_elem > 0 && theta.n_elem > 0)
    {
        ssq_sum += arma::dot(theta, gc.P_Q * theta);
    }
    if (ic.active && ic.P_W.n_elem > 0)
    {
        for (unsigned int i = 0; i < N; i++)
        {
            ssq_sum += arma::dot(psi.col(i), ic.P_W * psi.col(i));
        }
    }
    return ssq_sum / static_cast<double>(y.n_elem);
}

// Sibling of getAlpha for the PLS branch: solve theta from the cache, then the K decoupled
// group systems.
arma::mat getAlphaGlobal(const arma::mat &X, const arma::vec &y, const unsigned int &N,
                         arma::uvec &i_index, const unsigned int &p,
                         const arma::uvec &groups_hat, const bool robust,
                         const bool &parallel, const arma::mat &penalty,
                         const GlobalCache &gc, const IndCache &ic, arma::vec &theta_out,
                         arma::mat *psi_out, arma::vec *edf_out, double *edf_global_out,
                         arma::vec *edf_ind_out)
{
    arma::mat Sbar;
    std::vector<arma::mat> Dbi, Gbar, ZZk;
    std::vector<arma::vec> Zyb;
    theta_out = thetaGlobal(gc, penalty, groups_hat, N, &Sbar, &Dbi, &Gbar, &ZZk, &Zyb);
    const unsigned int K = arma::max(groups_hat);
    arma::mat alpha(K, p);
    for (unsigned int k = 0; k < K; k++)
    {
        arma::vec rhs = Zyb[k];
        if (gc.q_star > 0)
            rhs -= Gbar[k] * theta_out;
        alpha.row(k) = (Dbi[k] * rhs).t();
    }
    if (psi_out != nullptr)
    {
        *psi_out = recoverPsi(ic, gc, alpha, groups_hat, theta_out, N);
    }
    if (edf_out != nullptr || edf_global_out != nullptr || edf_ind_out != nullptr)
        jointEdf(X, gc, ic, groups_hat, Sbar, Dbi, Gbar, edf_out, edf_global_out, edf_ind_out);
    return alpha;
}

// Split-panel jackknife with a global block. STATIC + PLS only: neither fuse_time() nor
// grouped_tv_plm() exposes bias_correc, so there is no B-spline to rebuild -- v_t = t/T
// rebases when T halves, and Q_raw's expansion would be built against the full-panel basis.
// That is a preserved invariant, not a fact of nature, hence the guard in the callers.
//
// Both alpha AND theta are corrected, from a JOINT re-solve per half. Freezing theta at its
// full-panel value is not the jackknife of this estimator: the channel
// Dbar^-1 Gbar (theta_h - theta_full) does not scale with the half-panel length, so the
// weights 2 - 1 = 1 pass it through intact instead of differencing it away, and theta itself
// would keep its full O(1/T) bias.
SpjGlobalResult spjCorrecGlobal(const arma::mat &alpha_full, const arma::vec &theta_full,
                                const arma::mat &psi_full,
                                arma::mat &X, arma::vec &y, const arma::mat &Q_raw,
                                const arma::mat &W_raw,
                                const unsigned int &N, arma::uvec &i_index,
                                const unsigned int &p, const arma::uvec &groups_hat,
                                const bool &parallel, const unsigned int &q_star,
                                const unsigned int &q_ind,
                                const bool &P_Q_empty, const bool &P_W_empty)
{
    SpjGlobalResult out;
    out.alpha = alpha_full;
    out.theta = theta_full;
    out.psi = psi_full;
    if (Q_raw.n_cols == 0 && W_raw.n_cols == 0)
    {
        return out;
    }
    // The static-only invariant, asserted rather than assumed. A spline-expanded block
    // would have n_cols != q_star / q_ind, and its basis is built against the FULL panel:
    // v_t = t/T rebases when T halves, so each half would need its own basis
    if (Q_raw.n_cols != q_star || !P_Q_empty || W_raw.n_cols != q_ind || !P_W_empty)
    {
        Rcpp::stop("Internal error: the split-panel jackknife does not support a spline-expanded or penalized global or individual block");
    }
    // Same i_index for X, y, Q and W, so the odd observation dropped is the same row in all
    // four. Note getEvenT_* reorder rows into unit-blocked order
    arma::uvec i_index_trunc = getEvenT_index(i_index, N);
    arma::mat X_trunc = getEvenT_mat(X, N, i_index);
    arma::mat Q_trunc = getEvenT_mat(Q_raw, N, i_index);
    arma::mat W_trunc = getEvenT_mat(W_raw, N, i_index);
    arma::vec y_trunc = getEvenT_vec(y, N, i_index);

    const arma::uword q = Q_raw.n_cols;
    const arma::uword r = W_raw.n_cols;
    const unsigned int K_hat = arma::max(groups_hat);
    arma::cube alpha_cube(K_hat, p, 2);
    arma::mat theta_mat(q, 2);
    arma::cube psi_cube(r, N, 2);

    for (unsigned int h = 1; h < 3; h++)
    {
        arma::mat X_half = splitMatInHalf(X_trunc, N, i_index_trunc, h);
        arma::mat Q_half = splitMatInHalf(Q_trunc, N, i_index_trunc, h);
        arma::mat W_half = splitMatInHalf(W_trunc, N, i_index_trunc, h);
        arma::vec y_half = splitVecInHalf(y_trunc, N, i_index_trunc, h);
        arma::uvec i_index_half = splitIndexInHalf(i_index_trunc, h);
        // ONE netFE call, ONE i_index. The half-panel unit means are NOT the full-panel
        // means, so a full-panel Q_tilde must never be reused here. Slice boundaries come
        // from the built matrices' own n_cols, never from the counts. Named lvalue, because
        // netFE takes arma::mat&
        arma::mat XQW_half = join_rows(join_rows(X_half, Q_half), W_half);
        std::vector<arma::mat> data = netFE(y_half, XQW_half, "PLS", N, i_index_half);
        arma::vec y_h = data[0];
        arma::mat X_h = data[1].cols(0, p - 1);
        arma::mat Q_h = (q > 0) ? arma::mat(data[1].cols(p, p + q - 1)) : arma::mat(y_h.n_elem, 0);
        arma::mat W_h = (r > 0) ? arma::mat(data[1].cols(p + q, p + q + r - 1)) : arma::mat(y_h.n_elem, 0);
        std::vector<arma::uvec> rows_h = unitRows(i_index_half, N);
        std::vector<arma::uword> T_i_h;
        IndCache ic_h = buildIndCache(X_h, Q_h, W_h, y_h, W_half, N, rows_h, arma::mat());
        GlobalCache gc_h = buildGlobalCache(X_h, Q_h, y_h, Q_half, N, rows_h,
                                            arma::mat(), ic_h, T_i_h);
        arma::vec theta_h;
        arma::mat psi_h;
        // robust = TRUE so thetaGlobal's pinv and getGroupwiseOLS agree on the same Gram
        alpha_cube.slice(h - 1) = getAlphaGlobal(X_h, y_h, N, i_index_half, p, groups_hat,
                                                 TRUE, parallel, arma::mat(), gc_h, ic_h,
                                                 theta_h, &psi_h);
        theta_mat.col(h - 1) = theta_h;
        if (r > 0)
        {
            psi_cube.slice(h - 1) = psi_h;
        }
    }
    // Materialise the slice/column means first: arma cannot subtract a cube-op from a mat
    arma::mat alpha_mean = arma::mean(alpha_cube, 2);
    arma::vec theta_mean = arma::mean(theta_mat, 1);
    out.alpha = 2.0 * alpha_full - alpha_mean;
    out.theta = 2.0 * theta_full - theta_mean;
    if (r > 0)
    {
        // psi is the incidental-parameter block, so it carries the O(1/T) bias the
        // jackknife exists to remove; correcting alpha and theta while leaving psi at its
        // full-panel value would report a corrected fit whose most bias-prone parameters
        // are uncorrected
        arma::mat psi_mean = arma::mean(psi_cube, 2);
        out.psi = 2.0 * psi_full - psi_mean;
    }
    return out;
}

// Can the split-panel jackknife be applied to the global block at all? Decided ONCE, in the
// serial preamble of the calling routine, and all-or-none across the whole lambda grid.
//
// Three reasons for that placement. (i) Rcpp::stop / Rcpp::warning are undefined behaviour
// from an RcppParallel worker, and spjCorrec is reachable from PagflLambdaWorker. (ii) The
// half caches depend on (X, Q, y, i_index) only -- not on lambda and not on groups_hat --
// so nothing here needs the grouping. (iii) Deciding per lambda would corrupt model
// selection: IC() is fed the POST-correction alpha, which is not the SSR minimiser, so a
// skipped lambda would get a lower fitness term and hence a lower IC, and skips fire
// preferentially at large K_hat -- biasing K_hat upward, silently.
//
// The checks run UNIT-WISE, which is grouping-free and therefore computable here. The
// unit-wise condition is stronger than the group-wise one for every partition, so passing it
// guarantees the correction is safe at every lambda and every K_hat. Conservative in the
// safe direction, and for the static pair (p is typically 1-3) it essentially never binds.
//
// The rank comparison is the check that matters. A global regressor that varies over the
// first half but is within-unit constant over the second leaves the half-panel system
// singular; pinv then returns theta_h = 0 as the min-norm solution and
// 2*theta_full - (theta_1 + 0)/2 is garbage, with no error and no NaN. The degrees-of-freedom
// surplus does not catch it. It is also why robust = TRUE inside spjCorrecGlobal cannot be
// relied on to fail loudly: it replaces ols_chol's throw with pinv's silent answer.
bool spjGlobalFeasible(const arma::mat &Q_raw, const arma::mat &W_raw, arma::mat &X, arma::vec &y,
                       const unsigned int &N, arma::uvec &i_index, const unsigned int &p,
                       const GlobalCache &gc_full, const IndCache &ic_full,
                       const arma::uvec &groups, const bool &verbose)
{
    if (!gc_full.active)
    {
        return true; // neither block: the legacy jackknife path is unaffected
    }
    arma::uvec i_index_trunc = getEvenT_index(i_index, N);
    arma::mat X_trunc = getEvenT_mat(X, N, i_index);
    arma::mat Q_trunc = getEvenT_mat(Q_raw, N, i_index);
    arma::mat W_trunc = getEvenT_mat(W_raw, N, i_index);
    arma::vec y_trunc = getEvenT_vec(y, N, i_index);
    const arma::uword q = Q_raw.n_cols;
    const arma::uword r = W_raw.n_cols;
    // Per-unit reference strength of the individual block on the FULL panel. The ind
    // analogue of the global rank comparison below, and it binds far more often: unit i
    // has only T_i/2 rows against q_ind columns on a half, so a unit identified on the full
    // panel can be rank deficient on one half. pinv then returns psi_i = 0 and
    // 2*psi_full - (psi_1 + 0)/2 is garbage, with no error and no NaN
    arma::vec ref_ind(N, arma::fill::zeros);
    if (ic_full.active)
    {
        for (unsigned int i = 0; i < N; i++)
        {
            arma::vec cn = arma::sqrt(arma::clamp(ic_full.WtW_i[i].diag(), arma::datum::eps, arma::datum::inf));
            const arma::mat Ds = arma::diagmat(1.0 / cn);
            arma::vec ev_i;
            if (!arma::eig_sym(ev_i, arma::symmatu(Ds * ic_full.WtW_i[i] * Ds)))
            {
                return false;
            }
            ref_ind(i) = ev_i.min();
        }
    }
    // Reference strength of the FULL panel, in un-equilibrated units. A rank test alone is
    // knife-edge: a half whose Q~ has collapsed to 1e-6 of its full-panel variation still
    // has full rank, looks perfectly conditioned once each half is scaled by its OWN column
    // norms, and yields a wildly wrong correction with no error and no NaN. Comparing
    // eigenvalues of the same quantity across full and half is scale consistent, subsumes
    // the rank test (0 < tol * x fires), and leaves three orders of headroom: a healthy
    // half legitimately carries about half the information
    // q == 0 is an ind-only model: there is no global Schur complement to reference, and
    // arma::min on the resulting empty eigenvalue vector would abort. The per-unit
    // individual comparison below is then the whole test
    double ref = 0.0;
    if (q > 0)
    {
        arma::vec ev_full;
        if (!arma::eig_sym(ev_full, globalSchur(gc_full, groups, p)))
        {
            return false;
        }
        ref = arma::min(ev_full);
    }

    for (unsigned int h = 1; h < 3; h++)
    {
        arma::mat X_half = splitMatInHalf(X_trunc, N, i_index_trunc, h);
        arma::mat Q_half = splitMatInHalf(Q_trunc, N, i_index_trunc, h);
        arma::mat W_half = splitMatInHalf(W_trunc, N, i_index_trunc, h);
        arma::vec y_half = splitVecInHalf(y_trunc, N, i_index_trunc, h);
        arma::uvec i_index_half = splitIndexInHalf(i_index_trunc, h);
        arma::mat XQW_half = join_rows(join_rows(X_half, Q_half), W_half);
        std::vector<arma::mat> data = netFE(y_half, XQW_half, "PLS", N, i_index_half);
        arma::vec y_h = data[0];
        arma::mat X_h = data[1].cols(0, p - 1);
        arma::mat Q_h = (q > 0) ? arma::mat(data[1].cols(p, p + q - 1)) : arma::mat(y_h.n_elem, 0);
        arma::mat W_h = (r > 0) ? arma::mat(data[1].cols(p + q, p + q + r - 1)) : arma::mat(y_h.n_elem, 0);
        std::vector<arma::uvec> rows_h = unitRows(i_index_half, N);
        std::vector<arma::uword> T_i_h;
        IndCache ic_h = buildIndCache(X_h, Q_h, W_h, y_h, W_half, N, rows_h, arma::mat());
        GlobalCache gc_h = buildGlobalCache(X_h, Q_h, y_h, Q_half, N, rows_h,
                                            arma::mat(), ic_h, T_i_h);
        // Per unit, the same eigenvalue comparison the global block uses, for the same
        // reason: a rank test alone is knife edge, and a half whose W~_i has collapsed to
        // 1e-6 of its full-panel variation still has full rank
        if (ic_full.active)
        {
            for (unsigned int i = 0; i < N; i++)
            {
                arma::vec cn = arma::sqrt(arma::clamp(ic_h.WtW_i[i].diag(), arma::datum::eps, arma::datum::inf));
                const arma::mat Ds = arma::diagmat(1.0 / cn);
                arma::vec ev_i;
                const bool ok_i = ic_h.active && arma::eig_sym(ev_i, arma::symmatu(Ds * ic_h.WtW_i[i] * Ds));
                if (!ok_i || ref_ind(i) <= 0.0 || ev_i.min() < 1e-3 * ref_ind(i) ||
                    static_cast<double>(T_i_h[i]) - 1.0 < static_cast<double>(p + r))
                {
                    Rcpp::warning("The split-panel jackknife was skipped: the `ind_coef` regressors are not identified, or carry far less information, on one half of the panel for at least one cross-sectional unit. The reported coefficients are NOT bias corrected.");
                    return false;
                }
            }
        }
        if (q == 0)
        {
            continue; // ind-only model: the global comparison below has nothing to test
        }
        // Same partition as the full panel, so the comparison is like for like. The
        // half-panel surplus is not simply half: the per-unit fixed effects, the per-unit
        // individual block and the per-group block are charged again against a halved row
        // count
        const double surplus = globalSurplus(T_i_h, groups, p, static_cast<unsigned int>(r));
        arma::vec ev_h;
        const bool ok = gc_h.active && arma::eig_sym(ev_h, globalSchur(gc_h, groups, p));
        if (!ok || surplus < static_cast<double>(q) || ref <= 0.0 ||
            arma::min(ev_h) < 1e-3 * ref)
        {
            // Not gated on `verbose`: silently dropping a requested bias correction is
            // exactly what a scripted caller would fail to notice. Legal here -- this
            // function only ever runs in a serial preamble, never on a worker thread
            Rcpp::warning("The split-panel jackknife was skipped: the `global_coef` regressors are not identified, or carry far less information, on one half of the panel, so the half-panel and full-panel estimates are not comparable. The reported coefficients are NOT bias corrected.");
            return false;
        }
    }
    return true;
}

// Sibling of mergeTrivialGroups. Every candidate grouping re-solves theta exactly
// (Sec. 7.3): freezing it perturbs the criterion in a candidate-VARYING way, and merge
// decisions are near-ties by construction, so freezing can flip an assignment. Sbar is
// rebuilt in full per candidate -- the K p*^3/3 factorisations of the group refit next
// to it dominate anyway, and incremental state would have to track a base that the
// in-place greedy assignment keeps shifting.
arma::uvec mergeTrivialGroupsGlobal(arma::uvec &groups_hat, const arma::vec &y,
                                    const arma::mat &X, const float &min_group_frac,
                                    const unsigned int &N, arma::uvec &i_index,
                                    const unsigned int &p, const bool robust,
                                    const bool &parallel, const arma::mat &penalty,
                                    const GlobalCache &gc, const IndCache &ic)
{
    int limit = std::floor(min_group_frac * N);
    arma::uvec unique_groups = arma::unique(groups_hat);
    arma::uvec groupCardinality = arma::hist(groups_hat, unique_groups);
    arma::uvec trivialGroups = unique_groups.elem(arma::find(groupCardinality < limit));
    arma::uvec nonTrivialGroups = unique_groups.elem(arma::find(groupCardinality >= limit));
    arma::uvec trivialInd;
    if (trivialGroups.n_elem == 0 || nonTrivialGroups.n_elem == 0)
    {
        return groups_hat;
    }
    for (unsigned int i = 0; i < trivialGroups.n_elem; ++i)
    {
        trivialInd = arma::join_cols(trivialInd, arma::find(groups_hat == trivialGroups(i)));
    }
    arma::uvec groups_hat_tmp, groups_hat_tmp_label;
    for (unsigned int i = 0; i < trivialInd.n_elem; ++i)
    {
        arma::vec ssq_vec(nonTrivialGroups.n_elem);
        for (unsigned int j = 0; j < nonTrivialGroups.n_elem; ++j)
        {
            groups_hat_tmp = groups_hat;
            groups_hat_tmp(trivialInd(i)) = nonTrivialGroups(j);
            groups_hat_tmp_label = relabelGroups(groups_hat_tmp);
            arma::vec theta_tmp;
            // psi is recomputed per candidate for the same reason theta is: it depends on
            // the grouping through alpha_{g(i)}, and merge decisions are near-ties by
            // construction, so freezing it can flip an assignment. The CACHE is
            // grouping-free and stays outside this loop; only the solve moves inside
            arma::mat psi_tmp;
            arma::mat alpha_tmp = getAlphaGlobal(X, y, N, i_index, p, groups_hat_tmp_label, robust, parallel, penalty, gc, ic, theta_tmp, &psi_tmp);
            ssq_vec(j) = getSSQGlobal(y, X, alpha_tmp, groups_hat_tmp_label, N, gc, theta_tmp, ic, psi_tmp, penalty);
        }
        groups_hat(trivialInd(i)) = nonTrivialGroups(arma::index_min(ssq_vec));
    }
    return relabelGroups(groups_hat);
}

// Sibling of IC (:1350 keeps its float accumulators, byte-identical for its six
// existing callers). The fit carries Q~_i theta_hat -- omitting it distorts msr in a
// lambda-DEPENDENT way and corrupts lambda_hat and K_hat. The complexity term adds a
// flat rho*q*, constant over the lambda grid and so selection-neutral; q* is
// deliberately NOT charged per group, which would bias K_hat downward.
// `fit_log` mirrors IC(): TRUE gives log(msr) + penalty, FALSE gives msr + penalty. The
// time-varying routines use the log form, the static ones the level form. Defaulted to true
// so the two fuse_time call sites stay unchanged; every new caller must pass the same value
// as the IC() call it replaces, or lambda_hat and K_hat silently change -- no error, no NaN.
ICResult ICGlobal(const unsigned int &K, const arma::mat &alpha_hat, const arma::uvec &groups,
                  arma::vec &y_tilde, arma::mat &X_tilde, const double &rho,
                  const unsigned int &N, const GlobalCache &gc, const arma::vec &theta,
                  const IndCache &ic, const arma::mat &psi, const bool &fit_log,
                  const bool materialize)
{
    const int p = alpha_hat.n_cols;
    // N*q_ind, charged flat like q*: the individual block holds one coefficient vector per
    // unit regardless of the grouping, so the term is constant over the lambda grid and
    // therefore selection-neutral. Charging it per group would bias K_hat downward
    const double penalty = rho * (static_cast<double>(p) * K + static_cast<double>(gc.q_star) +
                                  static_cast<double>(N) * static_cast<double>(ic.q_ind));
    arma::vec fit, resid;
    if (materialize) {
        fit.set_size(y_tilde.n_elem);
        resid.set_size(y_tilde.n_elem);
    }
    double msr_sum = 0.0;
    for (unsigned int i = 0; i < N; ++i)
    {
        const arma::uvec &r = gc.rows[i];
        arma::vec fit_i = X_tilde.rows(r) * alpha_hat.row(groups(i) - 1).t();
        if (gc.q_star > 0)
        {
            fit_i += gc.Q_tilde.rows(r) * theta;
        }
        if (ic.active)
        {
            fit_i += ic.W_tilde.rows(r) * psi.col(i);
        }
        const arma::vec resid_i = y_tilde.elem(r) - fit_i;
        if (materialize) {
            fit(r) = fit_i;
            resid(r) = resid_i;
        }
        msr_sum += arma::accu(arma::square(resid_i));
    }
    const double msr = msr_sum / static_cast<double>(y_tilde.n_elem);
    ICResult output;
    output.IC = fit_log ? (std::log(msr) + penalty) : (msr + penalty);
    output.fitted = fit;
    output.resid = resid;
    output.msr = msr;
    return output;
}

// FUSE-TIME routine
AlgoResult fuse_time_algo(arma::vec &y_tilde, arma::mat &Z_tilde, arma::vec &invZcovY, arma::mat &invZcov, const arma::vec &delta_ini, const arma::vec &omega, arma::vec &v_old, const arma::mat &B, const unsigned int d, arma::uvec &i_index, unsigned int n_periods, const unsigned int N, const unsigned int n, const unsigned int p_star, const double lambda, const double &min_group_frac, const unsigned int &max_iter, const double &tol_convergence, const double &tol_group, const double &varrho, const bool &parallel, const bool &verbose, const GlobalCache &gc, const IndCache &ic, const arma::mat &penalty_mat = arma::mat())
{

    //------------------------------//
    // Initialize                   //
    //------------------------------//

    arma::vec delta = delta_ini;
    v_old.zeros();
    float lambda_star = n_periods * lambda / (2 * N);
    arma::vec ada_weights = omega * lambda_star / varrho;
    unsigned int iter = 0;
    unsigned int convergence_perc_out_old = 0;
    arma::vec resid, v_new, pi;
    double resid_norm;
    bool convergence_ind;
    unsigned int progress_increment, convergence_perc_out, convergence_perc;
    std::unique_ptr<RcppThread::ProgressBar> progress_bar;
    if (verbose) {
        progress_bar.reset(new RcppThread::ProgressBar(10000, 1));
    }
    bool progress_init = false;
    double resid0 = NA_REAL;
    double best_resid = std::numeric_limits<double>::infinity();
    double log_resid0 = 0.0, log_tol = 0.0;

    //------------------------------//
    // Run the algorithm            //
    //------------------------------//

    for (unsigned int i = 0; i < max_iter; i++)
    {
        // Update the ...
        // parameter estimates (step 2a)
        pi = getBeta(invZcovY, invZcov, varrho, v_old, delta, N, p_star);
        // parameter differences (step 2b)
        delta = getDelta(ada_weights, pi, v_old, varrho, N, p_star, parallel);
        // Lagrangian parameters (step 2c)
        resid = pairDifferences(pi, N, p_star) - delta;
        v_new = v_old + varrho * resid;
        // Check for convergence (step 2d)
        resid_norm = arma::norm(resid, "fro");
        convergence_perc = tol_convergence / resid_norm;

        // if (verbose)
        // {
        //   convergence_perc_out = std::floor(convergence_perc * 10000);
        //   convergence_perc_out = (convergence_perc_out > 10000) ? 10000 : convergence_perc_out;
        //
        //   if (convergence_perc_out > convergence_perc_out_old)
        //   {
        //     progress_increment = convergence_perc_out - convergence_perc_out_old;
        //     for (unsigned int a = 0; a < progress_increment; a++)
        //     {
        //       progress_bar++;
        //     }
        //   }
        //   convergence_perc_out_old = convergence_perc_out;
        // }
        if (verbose)
        {
          // --- Log-scale progress (roughly linear for exponential convergence) ---
          if (!progress_init)
          {
            resid0     = std::max(resid_norm, tol_convergence * 10.0); // ensure > tol
            best_resid = resid_norm;
            log_resid0 = std::log(resid0);
            log_tol    = std::log(tol_convergence);
            progress_init = true;
          }

          // Monotone progress even if resid_norm wiggles
          best_resid = std::min(best_resid, resid_norm);

          // Avoid log(0)
          const double r_safe = std::max(best_resid, tol_convergence * 1e-12);

          double prog = (log_resid0 - std::log(r_safe)) / (log_resid0 - log_tol);
          prog = std::min(1.0, std::max(0.0, prog));

          // Blend with iteration progress to ensure steady motion
          const double prog_iter = static_cast<double>(i + 1) / static_cast<double>(max_iter);
          prog = std::max(prog, prog_iter);

          convergence_perc_out = static_cast<unsigned int>(std::floor(prog * 10000.0));
          convergence_perc_out = (convergence_perc_out > 10000) ? 10000 : convergence_perc_out;

          if (convergence_perc_out > convergence_perc_out_old)
          {
            progress_increment = convergence_perc_out - convergence_perc_out_old;

            for (unsigned int a = 0; a < progress_increment; a++)
            {
              (*progress_bar)++;
            }
          }

          convergence_perc_out_old = convergence_perc_out;
        }

        iter++;
        convergence_ind = resid_norm < tol_convergence;
        if (convergence_ind) break;
        v_old = v_new;
    }

    //------------------------------//
    // Pull the grouping            //
    //------------------------------//

    // Assign preliminary group adherences
    arma::uvec groups_hat_prelim = getGroups(pi, p_star, N, tol_group);
    // Kick out trivial groups
    arma::uvec groups_hat;
    arma::mat R;
    if (min_group_frac > 0.0)
    {
        if (gc.active)
        {
            groups_hat = mergeTrivialGroupsGlobal(groups_hat_prelim, y_tilde, Z_tilde, min_group_frac, N, i_index, p_star, TRUE, parallel, penalty_mat, gc, ic);
        }
        else
        {
            groups_hat = mergeTrivialGroups(groups_hat_prelim, y_tilde, Z_tilde, R, "PLS", min_group_frac, N, i_index, p_star, TRUE, parallel, penalty_mat);
        }
    }
    else
    {
        groups_hat = groups_hat_prelim;
    }
    // Get the total number of groups
    int K_hat = arma::max(groups_hat);

    //------------------------------//
    // Post lasso estimates         //
    //------------------------------//

    const bool penalized = penalty_mat.n_elem > 0;
    arma::vec edf_vec, edf_ind;
    if (penalized)
    {
        edf_vec.set_size(K_hat);
    }
    arma::vec theta_hat;
    arma::mat psi_hat;
    double edf_global = arma::datum::nan;
    arma::mat xi_mat_vec;
    if (gc.active)
    {
        xi_mat_vec = getAlphaGlobal(Z_tilde, y_tilde, N, i_index, p_star, groups_hat, TRUE, parallel, penalty_mat, gc, ic, theta_hat,
                                    &psi_hat, penalized ? &edf_vec : nullptr, penalized ? &edf_global : nullptr,
                                    penalized ? &edf_ind : nullptr);
    }
    else
    {
        xi_mat_vec = getAlpha(Z_tilde, y_tilde, R, "PLS", N, i_index, p_star, groups_hat, TRUE, parallel, penalty_mat, penalized ? &edf_vec : nullptr);
    }

    //------------------------------//
    // Output                       //
    //------------------------------//

    AlgoResult output;
    output.alpha_hat = xi_mat_vec;
    output.K_hat = K_hat;
    output.groups_hat = groups_hat;
    output.iter = iter;
    output.convergence_ind = convergence_ind;
    output.edf = edf_vec;
    output.edf_ind = edf_ind;
    output.theta_hat = theta_hat;
    output.psi_hat = psi_hat;
    output.edf_global = edf_global;
    return output;
}

// Worker that solves one FUSE-TIME lambda per task. See PagflLambdaWorker
// for rationale.
struct FuseTimeLambdaWorker : public RcppParallel::Worker
{
    arma::vec &y_tilde; arma::mat &Z_tilde;
    arma::vec &invZcovY; arma::mat &invZcov;
    const arma::vec &delta_init; const arma::vec &omega;
    const arma::mat &B;
    const unsigned int d;
    const arma::uvec &i_index_in;
    const unsigned int n_periods;
    const unsigned int N, n, p_star;
    const arma::vec &lambda_vec;
    const double min_group_frac;
    const unsigned int max_iter;
    const double tol_convergence, tol_group, varrho, rho;
    const bool materialize;
    const arma::mat &penalty_mat;
    const GlobalCache &gc;
    const IndCache &ic;
    std::vector<AlgoResult> &algo_results;
    std::vector<ICResult>   &ic_results;

    FuseTimeLambdaWorker(arma::vec &y_tilde_, arma::mat &Z_tilde_,
                         arma::vec &invZcovY_, arma::mat &invZcov_,
                         const arma::vec &delta_init_, const arma::vec &omega_,
                         const arma::mat &B_, unsigned int d_,
                         const arma::uvec &i_index_, unsigned int n_periods_,
                         unsigned int N_, unsigned int n_, unsigned int p_star_,
                         const arma::vec &lambda_vec_, double min_group_frac_,
                         unsigned int max_iter_, double tol_convergence_, double tol_group_,
                         double varrho_, double rho_, bool materialize_,
                         const arma::mat &penalty_mat_,
                         const GlobalCache &gc_, const IndCache &ic_,
                         std::vector<AlgoResult> &algo_results_,
                         std::vector<ICResult> &ic_results_)
        : y_tilde(y_tilde_), Z_tilde(Z_tilde_),
          invZcovY(invZcovY_), invZcov(invZcov_),
          delta_init(delta_init_), omega(omega_),
          B(B_), d(d_),
          i_index_in(i_index_), n_periods(n_periods_),
          N(N_), n(n_), p_star(p_star_),
          lambda_vec(lambda_vec_), min_group_frac(min_group_frac_),
          max_iter(max_iter_),
          tol_convergence(tol_convergence_), tol_group(tol_group_),
          varrho(varrho_), rho(rho_), materialize(materialize_),
          penalty_mat(penalty_mat_), gc(gc_), ic(ic_),
          algo_results(algo_results_), ic_results(ic_results_) {}

    void operator()(std::size_t begin, std::size_t end)
    {
        for (std::size_t l = begin; l < end; l++) {
            arma::vec v_old_local(n, arma::fill::zeros);
            arma::uvec i_index_local = i_index_in;
            algo_results[l] = fuse_time_algo(
                y_tilde, Z_tilde, invZcovY, invZcov, delta_init, omega, v_old_local,
                B, d, i_index_local, n_periods, N, n, p_star,
                lambda_vec[l], min_group_frac, max_iter, tol_convergence, tol_group,
                varrho, /*parallel=*/false, /*verbose=*/false, gc, ic, penalty_mat);
            if (gc.active)
            {
                ic_results[l] = ICGlobal(
                    algo_results[l].K_hat, algo_results[l].alpha_hat, algo_results[l].groups_hat,
                    y_tilde, Z_tilde, rho, N, gc, algo_results[l].theta_hat, ic,
                    algo_results[l].psi_hat, /*fit_log=*/true, materialize);
            }
            else
            {
                ic_results[l] = IC(
                    algo_results[l].K_hat, algo_results[l].alpha_hat, algo_results[l].groups_hat,
                    y_tilde, Z_tilde, rho, N, i_index_local, /*fit_log=*/true, materialize);
            }
        }
    }
};

// Combine the FUSE-TIME algo and the IC
// [[Rcpp::export]]
Rcpp::List fuse_time_routine(arma::vec &y, arma::mat &X, arma::mat &X_const, arma::mat &X_global, arma::mat &X_global_const, arma::mat &X_ind, arma::mat &X_ind_const, const unsigned int &d, const unsigned int &M, arma::uvec &i_index, const arma::uvec &t_index, const unsigned int &N, const unsigned int &p_const, const unsigned int &p_global, const unsigned int &p_global_const, const unsigned int &p_ind, const unsigned int &p_ind_const, const Rcpp::CharacterVector &ind_names, const Rcpp::CharacterVector &i_labels, const arma::vec &lambda_vec, const double &kappa, const double &min_group_frac, const unsigned int &max_iter, const double &tol_convergence, const double &tol_group, const double &varrho, const double &rho, const bool &parallel, const bool &verbose, const arma::mat &penalty_mat, const arma::mat &penalty_mat_global, const arma::mat &penalty_mat_ind, const bool compact = false)
{

    //------------------------------//
    // Build the B-spline basis     //
    //------------------------------//

    unsigned int n_periods = arma::max(t_index);
    arma::vec knots = arma::linspace(1, n_periods, M + 2);
    arma::vec support = arma::regspace<arma::vec>(1, n_periods);
    arma::mat B = bspline_system(support, d, knots, TRUE);
    arma::mat Z;
    Z = buildZ(X, B, t_index, X.n_cols);
    if (p_const > 0)
    {
        Z = join_rows(Z, X_const);
    }
    // Global block. The empty-block sentinel handed over from R is a 1x1 NA matrix, so
    // the counts, not the column dimensions, decide whether a block is present.
    arma::mat Q(y.n_elem, 0);
    if (p_global > 0)
    {
        Q = buildZ(X_global, B, t_index, p_global);
    }
    if (p_global_const > 0)
    {
        Q = join_rows(Q, X_global_const);
    }
    // Individual block. Same layout convention as the global one:
    // [w_1 (x) b', ..., X_ind_const], time-varying blocks first, J columns each,
    // constants last
    arma::mat W_ind(y.n_elem, 0);
    if (p_ind > 0)
    {
        W_ind = buildZ(X_ind, B, t_index, p_ind);
    }
    if (p_ind_const > 0)
    {
        W_ind = join_rows(W_ind, X_ind_const);
    }

    //------------------------------//
    // Preliminaries                //
    //------------------------------//

    // Net out fixed effects. Q and W go through the same netFE call as Z, so all three are
    // demeaned by one code path with one i_index (Sec. 7.0). Slice boundaries come from the
    // built matrices' own n_cols, never from the counts: R sends a 1x1 NA sentinel for an
    // empty block, which would shift every downstream column
    arma::mat ZQW = Z;
    if (Q.n_cols > 0)
    {
        ZQW = arma::mat(join_rows(ZQW, Q));
    }
    if (W_ind.n_cols > 0)
    {
        ZQW = arma::mat(join_rows(ZQW, W_ind));
    }
    std::vector<arma::mat> data = netFE(y, ZQW, "PLS", N, i_index);
    arma::vec y_tilde = data[0];
    arma::mat Z_tilde = data[1].cols(0, Z.n_cols - 1);
    arma::mat Q_tilde(y.n_elem, 0);
    if (Q.n_cols > 0)
    {
        Q_tilde = data[1].cols(Z.n_cols, Z.n_cols + Q.n_cols - 1);
    }
    arma::mat W_tilde(y.n_elem, 0);
    if (W_ind.n_cols > 0)
    {
        W_tilde = data[1].cols(Z.n_cols + Q.n_cols, Z.n_cols + Q.n_cols + W_ind.n_cols - 1);
    }

    // Compute some constants
    unsigned int p_star = Z.n_cols;
    unsigned int n = N * (N - 1) * p_star / 2;

    // Optional smoothness penalty on the spline coefficients
    const bool penalized = penalty_mat.n_elem > 0;
    if (penalized && (penalty_mat.n_rows != p_star || penalty_mat.n_cols != p_star))
    {
        Rcpp::stop("`penalty_mat` must be a square matrix matching the total number of spline coefficients");
    }

    //------------------------------//
    // Global block                 //
    //------------------------------//

    if (Q_tilde.n_cols > 0 && penalized &&
        (penalty_mat_global.n_rows != Q_tilde.n_cols || penalty_mat_global.n_cols != Q_tilde.n_cols))
    {
        Rcpp::stop("`penalty_mat_global` must be a square matrix matching the size of the global block");
    }
    if (W_tilde.n_cols > 0 && penalized &&
        (penalty_mat_ind.n_rows != W_tilde.n_cols || penalty_mat_ind.n_cols != W_tilde.n_cols))
    {
        Rcpp::stop("`penalty_mat_ind` must be a square matrix matching the size of the individual block");
    }
    std::vector<arma::uword> T_i;
    std::vector<arma::uvec> rows = unitRows(i_index, N);
    // psi is concentrated out FIRST, so every Gram the global Schur consumes below is
    // already the M-weighted one. P_W enters A_i ONCE, never N times: psi_i is a singleton
    // group in both the ADMM and the post-Lasso stage, so there is nothing to fuse
    IndCache ic = buildIndCache(Z_tilde, Q_tilde, W_tilde, y_tilde, W_ind, N, rows,
                                penalized ? penalty_mat_ind : arma::mat());
    GlobalCache gc = buildGlobalCache(Z_tilde, Q_tilde, y_tilde, Q, N, rows,
                                      penalized ? penalty_mat_global : arma::mat(), ic, T_i);
    if (gc.active)
    {
        // regspace(1, N): the ADMM stage has free pi_i, so the unit-wise partition is the
        // exact condition here, and it is conservative for the post-Lasso stage
        checkIndIdentification(gc, ic, T_i, arma::regspace<arma::uvec>(1, N), p_star, B.n_cols,
                               p_ind, ind_names, i_labels, /*groups_final=*/false, verbose);
        checkGlobalIdentification(gc, T_i, arma::regspace<arma::uvec>(1, N), p_star, B.n_cols, p_global, ic.q_ind, verbose);
    }

    //------------------------------//
    // Initial estimates            //
    //------------------------------//

    // Build a predictor block matrix (either block-wise or once, depending on the dimensionality)
    std::tuple<arma::sp_mat, arma::sp_mat, arma::mat> Z_block_vec = buildDiagX(Z_tilde, y_tilde, N, i_index, arma::regspace<arma::uvec>(1, N), TRUE, parallel);
    arma::sp_mat Z_block = std::get<0>(Z_block_vec);
    arma::sp_mat ZtZ = std::get<1>(Z_block_vec);
    arma::vec pi = std::get<2>(Z_block_vec);
    arma::mat Zty = Z_block.t() * y_tilde;
    if (gc.active)
    {
        // Joint preliminary estimates over (pi, theta), Sec. 7.1. buildDiagX above and
        // getGroupwiseOLS below both ignore Q entirely, so with a global block they are
        // omitted-variable biased whenever Q~ correlates with Z~ -- which contaminates
        // every adaptive weight and hence the entire penalty path.
        pi = prelimGlobal(gc, penalty_mat, N, p_star);
    }
    else if (penalized)
    {
        // Penalized preliminary estimates pi_i = (Z_i'Z_i + P)^-1 Z_i'y_i (one
        // 'group' per unit); they feed the adaptive weights and the ADMM
        // initialization, keeping both consistent with the penalized criterion
        arma::uvec unit_groups = arma::regspace<arma::uvec>(1, N);
        arma::mat pi_mat = getGroupwiseOLS(y_tilde, Z_tilde, N, i_index, unit_groups, p_star, TRUE, parallel, penalty_mat);
        pi = arma::vectorise(pi_mat.t());
    }
    // Pre-invert the predictor var-cov matrix. pinv is intentional here:
    // Z = kron(X, B) introduces near-collinearity from the B-spline basis,
    // and on unbalanced panels some Z_i'Z_i blocks are rank-deficient. pinv
    // regularizes via SVD truncation of small singular values; inv_sympd
    // does not, and tests on unbalanced/const_coef fixtures fail because
    // huge condition number breaks ADMM convergence.
    arma::mat ZtZLambda = arma::mat(ZtZ);
    addPairLaplacian(ZtZLambda, N, p_star, varrho);
    if (penalized)
    {
        // Smoothness penalty in ADMM primal step 1: the system matrix becomes
        // Z'Z + I_N (x) P + varrho * Lambda'Lambda (added per diagonal block
        // to avoid materializing kron(I_N, P)). P enters unscaled, matching
        // the (Z'Z + P) xi = Z'y semantics of the group-wise estimator
        for (unsigned int i = 0; i < N; i++)
        {
            const arma::uword s = static_cast<arma::uword>(i) * p_star;
            ZtZLambda.submat(s, s, s + p_star - 1, s + p_star - 1) += penalty_mat;
        }
    }
    if (ic.active)
    {
        // Concentrating psi out folds in the same way, but the correction IS block
        // diagonal: W~ = blkdiag(W~_i), so no row is mixed across units and there is no
        // stacked U, no eigendecomposition and no chunked subtraction. Copying the global
        // shape below would manufacture spurious off-diagonal blocks (the mirror of Trap 1).
        // P_W entered A_i ONCE, not N times: psi_i is a singleton group in both stages
        for (unsigned int i = 0; i < N; i++)
        {
            const arma::uword s = static_cast<arma::uword>(i) * p_star;
            const arma::mat AW_Z = ic.A_i[i] * ic.WtZ_i[i];
            ZtZLambda.submat(s, s, s + p_star - 1, s + p_star - 1) -= ic.WtZ_i[i].t() * AW_Z;
            Zty.rows(s, s + p_star - 1) -= ic.WtZ_i[i].t() * (ic.A_i[i] * ic.Wty_i[i]);
        }
        ZtZLambda = arma::symmatu(ZtZLambda);
    }
    if (gc.q_star > 0)
    {
        // Concentrating theta out contributes exactly two rank-q* Schur corrections
        // (Sec. 5.2): Z'Z - G A G' and Z'y~ - G A Q~'y~. Both are lambda-, a- and
        // v-free, so they fold into this pre-loop setup at zero per-iteration cost and
        // the ADMM loop itself is untouched.
        //
        // Note the correction is NOT block diagonal: M mixes rows across units, so the
        // off-diagonal blocks -G_i A G_j' are real coupling. Projecting the data once
        // and reusing the unit-wise routine would drop them (Trap 1).
        arma::mat G(static_cast<arma::uword>(N) * p_star, gc.q_star);
        for (unsigned int i = 0; i < N; i++)
        {
            const arma::uword s = static_cast<arma::uword>(i) * p_star;
            G.rows(s, s + p_star - 1) = gc.G_i[i];
        }
        // Symmetric square root, never Cholesky: Q~'Q~ + N*P_Q is exactly singular
        // whenever a global time-varying regressor is within-unit constant, which
        // Sec. 8 explicitly permits, and chol() throws on precisely that input.
        arma::vec ev;
        arma::mat evec;
        if (!arma::eig_sym(ev, evec, arma::symmatu(gc.A_admm)))
        {
            Rcpp::stop("Failed to factorise the global projection matrix");
        }
        const arma::mat U = G * (evec * arma::diagmat(arma::sqrt(arma::clamp(ev, 0.0, arma::datum::inf))));
        // Subtract in column chunks; forming U*U.t() in one go would create an extra
        // (N p*)^2 temporary and double the peak the R side already warns about
        const arma::uword ncol_tot = ZtZLambda.n_cols;
        const arma::uword chunk = std::min<arma::uword>(ncol_tot, 1024);
        for (arma::uword j0 = 0; j0 < ncol_tot; j0 += chunk)
        {
            const arma::uword j1 = std::min<arma::uword>(j0 + chunk - 1, ncol_tot - 1);
            ZtZLambda.cols(j0, j1) -= U * U.rows(j0, j1).t();
        }
        ZtZLambda = arma::symmatu(ZtZLambda);
        Zty -= arma::mat(G * (gc.A_admm * gc.Qty));
    }
    arma::mat invZcov = arma::pinv(ZtZLambda);
    arma::vec invZcovY = invZcov * Zty;

    //------------------------------//
    // Initialize the algorithm     //
    //------------------------------//

    // Parameter differences
    arma::vec delta = pairDifferences(pi, N, p_star);
    // Lagrangian parameters
    arma::vec v_old(n, fill::zeros);
    // Compute the adaptive weights
    arma::vec omega = getOmega(delta, kappa, N, p_star);

    //------------------------------//
    // Run the algorithm            //
    //------------------------------//

    std::vector<AlgoResult> algo_results(lambda_vec.n_elem);
    std::vector<ICResult>   ic_results(lambda_vec.n_elem);

    const bool outer_par = parallel && lambda_vec.n_elem > 2;
    if (outer_par)
    {
        FuseTimeLambdaWorker worker(
            y_tilde, Z_tilde, invZcovY, invZcov, delta, omega,
            B, d, i_index, n_periods, N, n, p_star,
            lambda_vec, min_group_frac, max_iter, tol_convergence, tol_group,
            varrho, rho, !compact, penalty_mat, gc, ic, algo_results, ic_results);
        RcppParallel::parallelFor(0, lambda_vec.n_elem, worker);
        if (verbose) {
            for (unsigned int l = 0; l < lambda_vec.n_elem; l++) {
                Rcout << "Lambda " << l + 1 << "/" << lambda_vec.n_elem
                      << ": lambda=" << lambda_vec[l]
                      << " K_hat=" << algo_results[l].K_hat
                      << " IC=" << ic_results[l].IC
                      << " converged=" << algo_results[l].convergence_ind << "\n";
            }
        }
    }
    else
    {
        for (unsigned int l = 0; l < lambda_vec.n_elem; l++)
        {
          if (verbose) Rcout << "Lambda: " << lambda_vec[l] << " (" << l + 1 << "/" << lambda_vec.n_elem << ")" << "\n";
            // Estimate
            algo_results[l] = fuse_time_algo(y_tilde, Z_tilde, invZcovY, invZcov, delta, omega, v_old, B, d, i_index, n_periods, N, n, p_star, lambda_vec[l], min_group_frac, max_iter, tol_convergence, tol_group, varrho, parallel, verbose, gc, ic, penalty_mat);
            // Compute the Information Criterion
            if (gc.active)
            {
                ic_results[l] = ICGlobal(algo_results[l].K_hat, algo_results[l].alpha_hat, algo_results[l].groups_hat, y_tilde, Z_tilde, rho, N, gc, algo_results[l].theta_hat, ic, algo_results[l].psi_hat, true, !compact);
            }
            else
            {
                ic_results[l] = IC(algo_results[l].K_hat, algo_results[l].alpha_hat, algo_results[l].groups_hat, y_tilde, Z_tilde, rho, N, i_index, TRUE, !compact);
            }
        }
    }
    if (compact) {
        arma::uword winner = lambda_vec.n_elem;
        for (arma::uword l = 0; l < lambda_vec.n_elem; ++l) {
            const double score = ic_results[l].IC;
            if (!std::isnan(score) && (winner == lambda_vec.n_elem || score < ic_results[winner].IC))
                winner = l;
        }
        if (winner < lambda_vec.n_elem)
            ic_results[winner] = gc.active
                ? ICGlobal(algo_results[winner].K_hat, algo_results[winner].alpha_hat,
                           algo_results[winner].groups_hat, y_tilde, Z_tilde, rho, N,
                           gc, algo_results[winner].theta_hat, ic, algo_results[winner].psi_hat, true)
                : IC(algo_results[winner].K_hat, algo_results[winner].alpha_hat,
                     algo_results[winner].groups_hat, y_tilde, Z_tilde, rho, N, i_index, true);
    }
    // Translate POD results to R objects (serial, R-API-safe)
    Rcpp::List lambdalist(lambda_vec.n_elem);
    for (unsigned int l = 0; l < lambda_vec.n_elem; l++)
    {
        Rcpp::List estimOutput = Rcpp::List::create(
            Rcpp::Named("alpha_hat") = algo_results[l].alpha_hat,
            Rcpp::Named("K_hat") = algo_results[l].K_hat,
            Rcpp::Named("groups_hat") = algo_results[l].groups_hat.t(),
            Rcpp::Named("iter") = algo_results[l].iter,
            Rcpp::Named("convergence") = algo_results[l].convergence_ind);
        Rcpp::List IC_list = Rcpp::List::create(
            Rcpp::Named("IC") = ic_results[l].IC,
            Rcpp::Named("fitted") = ic_results[l].fitted,
            Rcpp::Named("resid") = ic_results[l].resid,
            Rcpp::Named("msr") = ic_results[l].msr);
        lambdalist[l] = Rcpp::List::create(
            Rcpp::Named("estimOutput") = estimOutput,
            Rcpp::Named("IC") = IC_list,
            Rcpp::Named("edf") = algo_results[l].edf,
            Rcpp::Named("theta_hat") = algo_results[l].theta_hat,
            Rcpp::Named("psi_hat") = algo_results[l].psi_hat.t(),
            Rcpp::Named("edf_global") = algo_results[l].edf_global,
            Rcpp::Named("edf_ind") = algo_results[l].edf_ind);
    }
    return lambdalist;
}

// Compute time varying coefficients from spline bases
// [[Rcpp::export]]
arma::cube getTVAlpha(const arma::mat &xi, const unsigned int &K_hat, const unsigned int &p, const unsigned int &n_periods, const arma::mat &B)
{
    arma::cube alpha_array(n_periods, p, K_hat, arma::fill::zeros);
    if (p == 0) return alpha_array;
    unsigned int J_star = xi.n_cols / p;
    for (unsigned int k = 0; k < K_hat; k++)
    {
        arma::mat xi_mat = xi.row(k);
        xi_mat.reshape(J_star, p);
        alpha_array.slice(k) = B * xi_mat;
    }
    return alpha_array;
}

// [[Rcpp::export]]
arma::cube delete_missing_t(const arma::uvec &i_index, const arma::uvec &t_index, const unsigned int &K_hat, const arma::vec &groups_hat, arma::cube &alpha_hat)
{
    arma::umat df = arma::join_rows(i_index, t_index);
    int n_periods = alpha_hat.n_rows;
    double min_t, max_t;
    arma::uvec g_k, current_indices;
    arma::umat tmp;
    arma::uvec row_indices;
    for (unsigned int k = 0; k < K_hat; k++)
    {
        g_k = arma::find(groups_hat == k + 1);
        arma::uvec row_indices_temp;
        for (unsigned int j = 0; j < g_k.n_elem; j++)
        {
            current_indices = arma::find(df.col(0) == g_k[j] + 1);
            row_indices_temp = arma::join_vert(row_indices_temp, current_indices);
        }
        row_indices = row_indices_temp;
        tmp = df.rows(row_indices);
        min_t = arma::min(tmp.col(1));
        max_t = arma::max(tmp.col(1));
        if (min_t > 1)
            alpha_hat.subcube(0, 0, k, min_t - 2, alpha_hat.n_cols - 1, k).fill(arma::datum::nan);
        if (max_t < n_periods)
            alpha_hat.subcube(max_t, 0, k, n_periods - 1, alpha_hat.n_cols - 1, k).fill(arma::datum::nan);
    }
    return alpha_hat;
}

// [[Rcpp::export]]
arma::vec fitMeasures(unsigned int &N, const unsigned int &k, arma::vec &y, arma::uvec &i_index, const std::string &method, const double &msr)
{
    arma::vec y_tilde;
    if (method == "PLS")
    {
        y_tilde = demeanIndVec(y, N, i_index);
    }
    else
    {
        y_tilde = fdIndVec(y, N, i_index);
    }
    arma::vec ssq;
    ssq = arma::sum(arma::pow(y_tilde, 2));
    unsigned int n = y_tilde.n_elem;
    double r_df = n - N - k;
    double ssr = msr * n;
    float r_se = sqrt(ssr / r_df);
    float r_sq = 1 - ssr / ssq(0, 0);
    float adj_r_sq = 1 - (1 - r_sq) * (n - 1) / r_df;
    arma::vec out = {r_df, r_sq, adj_r_sq, r_se};
    return out;
}

// [[Rcpp::export]]
arma::vec getFE(const arma::vec &y, const arma::uvec &i_index, const unsigned int &N, const std::string &method)
{
    arma::uvec ind_vec;
    arma::vec y_i;
    arma::uvec i_index_tilde = i_index;
    if (method == "PGMM")
    {
        i_index_tilde = deleteOneObsperI(i_index_tilde);
    }
    const auto rows = unitRows(i_index_tilde, N);
    arma::vec fe_vec(i_index_tilde.n_elem);
    double fe;
    for (unsigned int i = 0; i < N; i++)
    {
        ind_vec = rows[i];
        y_i = y.elem(ind_vec);
        fe = arma::mean(y_i);
        fe_vec(ind_vec).fill(fe);
    }
    return fe_vec;
}

// [[Rcpp::export]]
Rcpp::List tv_pagfl_oracle_routine(arma::vec &y, arma::mat &X, arma::mat &X_const, arma::mat &X_global, arma::mat &X_global_const, arma::mat &X_ind, arma::mat &X_ind_const, const unsigned int &d, const arma::uvec &groups, const unsigned int &M, arma::uvec &i_index, const arma::uvec &t_index, const unsigned int &N, const unsigned int &p_const, const unsigned int &p_global, const unsigned int &p_global_const, const unsigned int &p_ind, const unsigned int &p_ind_const, const Rcpp::CharacterVector &ind_names, const Rcpp::CharacterVector &i_labels, const double &rho, const bool &parallel, const bool &verbose, const arma::mat &penalty_mat, const arma::mat &penalty_mat_global, const arma::mat &penalty_mat_ind)
{

    //------------------------------//
    // Build the B-spline basis     //
    //------------------------------//

    unsigned int n_periods = arma::max(t_index);
    arma::vec knots = arma::linspace(1, n_periods, M + 2);
    arma::vec support = arma::regspace<arma::vec>(1, n_periods);
    arma::mat B = bspline_system(support, d, knots, TRUE);
    arma::mat Z;
    Z = buildZ(X, B, t_index, X.n_cols);
    if (p_const > 0)
    {
        Z = join_rows(Z, X_const);
    }
    // Global block. The empty-block sentinel handed over from R is a 1x1 NA matrix, so the
    // counts, not the column dimensions, decide whether a block is present
    arma::mat Q(y.n_elem, 0);
    if (p_global > 0)
    {
        Q = buildZ(X_global, B, t_index, p_global);
    }
    if (p_global_const > 0)
    {
        Q = join_rows(Q, X_global_const);
    }
    // Individual block. Same layout convention as the global one:
    // [w_1 (x) b', ..., X_ind_const], time-varying blocks first, J columns each,
    // constants last
    arma::mat W_ind(y.n_elem, 0);
    if (p_ind > 0)
    {
        W_ind = buildZ(X_ind, B, t_index, p_ind);
    }
    if (p_ind_const > 0)
    {
        W_ind = join_rows(W_ind, X_ind_const);
    }

    //------------------------------//
    // Preliminaries                //
    //------------------------------//

    unsigned int n_groups = arma::max(groups);
    // Net out fixed effects. Q and W go through the same netFE call as Z, so all three are
    // demeaned by one code path with one i_index (Sec. 7.0). Slice boundaries come from the
    // built matrices' own n_cols, never from the counts: R sends a 1x1 NA sentinel for an
    // empty block, which would shift every downstream column
    arma::mat ZQW = Z;
    if (Q.n_cols > 0)
    {
        ZQW = arma::mat(join_rows(ZQW, Q));
    }
    if (W_ind.n_cols > 0)
    {
        ZQW = arma::mat(join_rows(ZQW, W_ind));
    }
    std::vector<arma::mat> data = netFE(y, ZQW, "PLS", N, i_index);
    arma::vec y_tilde = data[0];
    arma::mat Z_tilde = data[1].cols(0, Z.n_cols - 1);
    arma::mat Q_tilde(y.n_elem, 0);
    if (Q.n_cols > 0)
    {
        Q_tilde = data[1].cols(Z.n_cols, Z.n_cols + Q.n_cols - 1);
    }
    arma::mat W_tilde(y.n_elem, 0);
    if (W_ind.n_cols > 0)
    {
        W_tilde = data[1].cols(Z.n_cols + Q.n_cols, Z.n_cols + Q.n_cols + W_ind.n_cols - 1);
    }
    // Compute some constants
    unsigned int p_star = Z.n_cols;
    // Optional smoothness penalty on the spline coefficients
    const bool penalized = penalty_mat.n_elem > 0;
    if (penalized && (penalty_mat.n_rows != p_star || penalty_mat.n_cols != p_star))
    {
        Rcpp::stop("`penalty_mat` must be a square matrix matching the total number of spline coefficients");
    }
    arma::vec edf_vec, edf_ind;
    if (penalized)
    {
        edf_vec.set_size(n_groups);
    }

    //------------------------------//
    // Global block                 //
    //------------------------------//

    if (Q_tilde.n_cols > 0 && penalized &&
        (penalty_mat_global.n_rows != Q_tilde.n_cols || penalty_mat_global.n_cols != Q_tilde.n_cols))
    {
        Rcpp::stop("`penalty_mat_global` must be a square matrix matching the size of the global block");
    }
    if (W_tilde.n_cols > 0 && penalized &&
        (penalty_mat_ind.n_rows != W_tilde.n_cols || penalty_mat_ind.n_cols != W_tilde.n_cols))
    {
        Rcpp::stop("`penalty_mat_ind` must be a square matrix matching the size of the individual block");
    }
    std::vector<arma::uword> T_i;
    std::vector<arma::uvec> rows = unitRows(i_index, N);
    // psi is concentrated out FIRST, so every Gram the global Schur consumes below is
    // already the M-weighted one. P_W enters A_i ONCE, never N times: psi_i is a singleton
    // group in both the ADMM and the post-Lasso stage, so there is nothing to fuse
    IndCache ic = buildIndCache(Z_tilde, Q_tilde, W_tilde, y_tilde, W_ind, N, rows,
                                penalized ? penalty_mat_ind : arma::mat());
    GlobalCache gc = buildGlobalCache(Z_tilde, Q_tilde, y_tilde, Q, N, rows,
                                      penalized ? penalty_mat_global : arma::mat(), ic, T_i);

    if (gc.active)
    {
        // The KNOWN grouping, not regspace(1, N): this routine only ever solves K group
        // blocks, so the unit-wise condition would hard-error identified models
        checkIndIdentification(gc, ic, T_i, groups, p_star, B.n_cols, p_ind, ind_names,
                               i_labels, /*groups_final=*/true, verbose);
        checkGlobalIdentification(gc, T_i, groups, p_star, B.n_cols, p_global, ic.q_ind, verbose);
    }

    //------------------------------//
    // Run the estimation           //
    //------------------------------//

    arma::vec theta_hat;
    arma::mat psi_hat;
    double edf_global = arma::datum::nan;
    arma::mat xi_mat_vec;
    if (gc.active)
    {
        // theta from the JOINT Schur complement over all K groups, never one theta per
        // group: that would fit K q* parameters instead of q* and is a different estimator.
        // psi, by contrast, IS one per unit -- that is what makes it the individual block
        xi_mat_vec = getAlphaGlobal(Z_tilde, y_tilde, N, i_index, p_star, groups, TRUE, parallel,
                                    penalty_mat, gc, ic, theta_hat, &psi_hat,
                                    penalized ? &edf_vec : nullptr,
                                    penalized ? &edf_global : nullptr,
                                    penalized ? &edf_ind : nullptr);
    }
    else
    {
        xi_mat_vec = getGroupwiseOLS(y_tilde, Z_tilde, N, i_index, groups, p_star, TRUE, parallel, penalty_mat, penalized ? &edf_vec : nullptr);
    }

    bool convergence = TRUE;
    Rcpp::List estimOutput = Rcpp::List::create(
        Rcpp::Named("alpha_hat") = xi_mat_vec,
        Rcpp::Named("K_hat") = n_groups,
        Rcpp::Named("groups_hat") = groups.t(),
        Rcpp::Named("iter") = 0,
        Rcpp::Named("convergence") = convergence);

    //------------------------------//
    // Compute the IC               //
    //------------------------------//

    // The global fit MUST enter the residuals, or fitted, residuals, msr, r.squared and
    // r.se are all wrong. fit_log = TRUE: this routine uses the log form of the IC
    ICResult ic_res = gc.active
                          ? ICGlobal(n_groups, xi_mat_vec, groups, y_tilde, Z_tilde, rho, N, gc, theta_hat, ic, psi_hat, TRUE)
                          : IC(n_groups, xi_mat_vec, groups, y_tilde, Z_tilde, rho, N, i_index, TRUE);
    Rcpp::List IC_list = Rcpp::List::create(
        Rcpp::Named("IC") = ic_res.IC,
        Rcpp::Named("fitted") = ic_res.fitted,
        Rcpp::Named("resid") = ic_res.resid,
        Rcpp::Named("msr") = ic_res.msr);

    //------------------------------//
    // Output                       //
    //------------------------------//

    Rcpp::List output = Rcpp::List::create(
        Rcpp::Named("estimOutput") = estimOutput,
        Rcpp::Named("IC") = IC_list,
        Rcpp::Named("edf") = edf_vec,
        Rcpp::Named("theta_hat") = theta_hat,
        Rcpp::Named("psi_hat") = psi_hat.t(),
        Rcpp::Named("edf_global") = edf_global,
        Rcpp::Named("edf_ind") = edf_ind);
    return output;
}

// [[Rcpp::export]]
Rcpp::List pagfl_oracle_routine(arma::vec &y, arma::mat &X, arma::mat &X_global, arma::mat &X_ind, const arma::uvec &groups, const std::string &method, arma::mat &Z, arma::uvec i_index, const arma::uvec &t_index, const unsigned int &N, const unsigned int &p_global, const unsigned int &p_ind, const Rcpp::CharacterVector &ind_names, const Rcpp::CharacterVector &i_labels, const bool &bias_correc, const double &rho, const bool &parallel, const bool &verbose)
{

    //------------------------------//
    // Preliminaries                //
    //------------------------------//

    unsigned int n_groups = arma::max(groups);
    unsigned int n_periods = arma::max(t_index);
    // The global block concentrates over the least-squares Gram, which the GMM objective
    // does not provide. Enforced in R too; this is the defensive backstop
    if (p_global > 0 && method == "PGMM")
    {
        Rcpp::stop("`global_coef` is only supported for `method = \"PLS\"`");
    }
    if (p_ind > 0 && method == "PGMM")
    {
        Rcpp::stop("`ind_coef` is only supported for `method = \"PLS\"`");
    }
    // Global and individual blocks, built alongside X so all three go through one netFE
    // call with one i_index
    arma::mat Q(y.n_elem, 0);
    if (p_global > 0)
    {
        Q = X_global;
    }
    arma::mat W_ind(y.n_elem, 0);
    if (p_ind > 0)
    {
        W_ind = X_ind;
    }
    // Named lvalue: netFE takes arma::mat&. Slice boundaries come from the built matrices'
    // own n_cols, never from the counts: R sends a 1x1 NA sentinel for an empty block
    arma::mat XQW = X;
    if (Q.n_cols > 0)
    {
        XQW = arma::mat(join_rows(XQW, Q));
    }
    if (W_ind.n_cols > 0)
    {
        XQW = arma::mat(join_rows(XQW, W_ind));
    }
    std::vector<arma::mat> data = netFE(y, XQW, method, N, i_index);
    arma::vec y_tilde = data[0];
    arma::mat X_tilde = data[1].cols(0, X.n_cols - 1);
    arma::mat Q_tilde(y.n_elem, 0);
    if (Q.n_cols > 0)
    {
        Q_tilde = data[1].cols(X.n_cols, X.n_cols + Q.n_cols - 1);
    }
    arma::mat W_tilde(y.n_elem, 0);
    if (W_ind.n_cols > 0)
    {
        W_tilde = data[1].cols(X.n_cols + Q.n_cols, X.n_cols + Q.n_cols + W_ind.n_cols - 1);
    }
    arma::mat Z_tilde;
    unsigned int p = X.n_cols;

    if (method == "PGMM")
    {
        Z_tilde = deleteObsMat(Z, N, i_index, TRUE);
        i_index = deleteOneObsperI(i_index);
        n_periods = n_periods - 1;
    }

    //------------------------------//
    // Global block                 //
    //------------------------------//

    std::vector<arma::uword> T_i;
    std::vector<arma::uvec> rows = unitRows(i_index, N);
    IndCache ic = buildIndCache(X_tilde, Q_tilde, W_tilde, y_tilde, W_ind, N, rows, arma::mat());
    GlobalCache gc = buildGlobalCache(X_tilde, Q_tilde, y_tilde, Q, N, rows, arma::mat(), ic, T_i);
    if (gc.active)
    {
        // The KNOWN grouping, not regspace(1, N): this routine only ever solves K group
        // blocks, so the unit-wise condition would hard-error identified models.
        // J = 1, p_global_tv = 0: no spline basis, so no direction can ever be benign
        checkIndIdentification(gc, ic, T_i, groups, p, 1, 0, ind_names, i_labels, /*groups_final=*/true, verbose);
        checkGlobalIdentification(gc, T_i, groups, p, 1, 0, ic.q_ind, verbose);
    }

    //------------------------------//
    // Run the estimation           //
    //------------------------------//

    arma::vec theta_hat;
    arma::mat psi_hat;
    arma::mat alpha_mat;
    if (gc.active)
    {
        alpha_mat = getAlphaGlobal(X_tilde, y_tilde, N, i_index, p, groups, TRUE, parallel,
                                   arma::mat(), gc, ic, theta_hat, &psi_hat);
    }
    else
    {
        alpha_mat = getAlpha(X_tilde, y_tilde, Z_tilde, method, N, i_index, p, groups, FALSE, parallel);
    }
    // Apply Split-panel Jackknife bias correction
    bool spj_applied = bias_correc;
    if (bias_correc)
    {
        arma::uvec i_index_tilde;
        if (method == "PGMM")
        {
            i_index_tilde = addOneObsperI(i_index);
        }
        else
        {
            i_index_tilde = i_index;
        }
        if (gc.active)
        {
            // Both blocks, jointly re-solved per half. Feasibility is decided first, so a
            // half on which theta is not estimable skips loudly instead of silently
            // returning pinv's min-norm answer
            // The KNOWN grouping: this routine solves K group blocks, so a unit-wise
            // feasibility test would drop the correction on identified models
            spj_applied = spjGlobalFeasible(Q, W_ind, X, y, N, i_index_tilde, p, gc, ic, groups, verbose);
            if (spj_applied)
            {
                SpjGlobalResult spj = spjCorrecGlobal(alpha_mat, theta_hat, psi_hat, X, y, Q,
                                                      W_ind, N, i_index_tilde, p, groups,
                                                      parallel, gc.q_star, ic.q_ind,
                                                      gc.P_Q.is_empty(), ic.P_W.is_empty());
                alpha_mat = spj.alpha;
                theta_hat = spj.theta;
                psi_hat = spj.psi;
            }
        }
        else
        {
            alpha_mat = spjCorrec(alpha_mat, X, y, Z, N, i_index_tilde, p, groups, method, parallel);
        }
    }

    //------------------------------//
    // Compute the IC               //
    //------------------------------//

    // The global fit MUST enter the residuals, or fitted, residuals, msr, r.squared and
    // r.se are all wrong. fit_log = FALSE: the static routines use the LEVEL form of the IC
    ICResult ic_res = gc.active
                          ? ICGlobal(n_groups, alpha_mat, groups, y_tilde, X_tilde, rho, N, gc, theta_hat, ic, psi_hat, FALSE)
                          : IC(n_groups, alpha_mat, groups, y_tilde, X_tilde, rho, N, i_index, FALSE);
    Rcpp::List IC_list = Rcpp::List::create(
        Rcpp::Named("IC") = ic_res.IC,
        Rcpp::Named("fitted") = ic_res.fitted,
        Rcpp::Named("resid") = ic_res.resid,
        Rcpp::Named("msr") = ic_res.msr);

    //------------------------------//
    // Output                       //
    //------------------------------//

    Rcpp::List output = Rcpp::List::create(
        Rcpp::Named("alpha_hat") = alpha_mat,
        Rcpp::Named("IC") = IC_list,
        Rcpp::Named("theta_hat") = theta_hat,
        Rcpp::Named("psi_hat") = psi_hat.t(),
        Rcpp::Named("spj_applied") = spj_applied);
    return output;
}
