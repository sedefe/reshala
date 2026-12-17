#include "reshala/lp/dual_simplex.h"

namespace reshala {

std::string RebuildCause2Str(RebuildCause cause) {
    switch (cause) {
        case RebuildCause::kHz:
            return "X3";
        case RebuildCause::kInit:
            return "Init";
        case RebuildCause::kAge:
            return "Lina aged";
        case RebuildCause::kMbOpt:
            return "Mb optimal";
        case RebuildCause::kMbInf:
            return "Mb infeasible";
        case RebuildCause::kNumIssue:
            return "Num issue";
        default:
            assert(false && "Unknown rebuild cause");
            return "";
    }
}

std::string NumIssue2Str(NumIssue ni) {
    switch (ni) {
        case NumIssue::kDegenBasis:
            return "Degenerate basis";
        case NumIssue::kAbnormalCn:
            return "Abnormal c_n update";
        case NumIssue::kApq:
            return "A_pq diverged";
        case NumIssue::kUnknown:
            return "Unknown";
        default:
            assert(false && "Unknown LinaResult");
            return "";
    }
}

std::ostream& operator<<(std::ostream& os, const DsStats& stats) {
    os << "DS: \n"
       << "\tLp iters: " << stats.n_iter << "\n"
       << "\tDropped : " << stats.n_dropped << "\n"
       << "\tFlips   : " << stats.n_flippable << "\n";
    if (stats.n_aborted > 0) {
        os << "\t" << COLOR_RED << stats.n_aborted << " aborted\n" COLOR_RESET;
    }
    for (auto& [k, v] : stats.num_issues) {
        if (v == 0) continue;
        os << "\t" << COLOR_RED << NumIssue2Str(k) << ": " << v << COLOR_RESET << "\n";
    }

    return os;
}

DsState DualSimplex::Store() const { return {c_n, x_b, d_n, basis, lina, sol.y}; }

void DualSimplex::Restore(const DsState& state) {
    c_n = state.c_n;
    x_b = state.x_b;
    d_n = state.d_n;
    basis = state.basis;
    lina = state.lina;
    sol.y = state.y;
}

void DualSimplex::RefreshSolution() {
    sol.x.resize(n);
    sol.slacks.resize(m);

    for (Index ic = 0; ic < m; ic++) {
        Index i_b = basis.Basis()[ic];
        if (i_b < n) {
            sol.x[i_b] = std::ldexp(x_b[ic], -scaling.col[i_b]);
        } else {
            sol.slacks[i_b - n] = std::ldexp(x_b[ic], scaling.row[i_b - n]);
        }
    }
    for (Index iv = 0; iv < n; iv++) {
        Index i_nb = basis.NonBasis()[iv];
        if (i_nb < n) {
            const Bounds& bnd = model_orig_->GetBounds(i_nb);
            sol.x[i_nb] = (d_n[iv] >= 0) ? bnd.le : bnd.ri;
        } else {
            const Bounds& rhs = model_orig_->GetRhs(i_nb - n);
            sol.slacks[i_nb - n] = (d_n[iv] >= 0) ? -rhs.ri : -rhs.le;
        }
    }

    sol.y = model_orig_->GetObj().evaluate(sol.x);
}

Scalar DualSimplex::GetXnValue(Index iv) const {
    // Todo обрабатывать свободные переменные, глядя на a_p
    const Bounds& bnd = model_.GetBounds(basis.NonBasis()[iv]);
    return (d_n[iv] >= 0) ? bnd.le : bnd.ri;
}

void DualSimplex::MulNLeft(const DenseVector& x, DenseVector& res) const {
    res.assign(n, 0.0);
    for (Index ic = 0; ic < m; ic++) {
        if (IsZero(x[ic])) continue;
        for (SvIterator el(model_.GetRow(ic)); el; ++el) {
            if (basis.Index2Nb()[el.index()] >= 0) {
                res[basis.Index2Nb()[el.index()]] += x[ic] * el.value();
            }
        }
    }
}

void DualSimplex::MulNRight(const DenseVector& x, DenseVector& res) const {
    res.assign(m, 0.0);
    for (Index iv = 0; iv < n; iv++) {
        if (IsZero(x[iv])) continue;
        Index inb = basis.NonBasis()[iv];
        for (SvIterator el(model_.GetCol(inb)); el; ++el) {
            res[el.index()] += el.value() * x[iv];
        }
    }
}

void DualSimplex::DebugPrint() {
    RefreshSolution();
    std::cout << "===== " << stats.n_iter << " y=" << sol.y << " =====\n";

    std::cout << basis;
    std::cout << "c_n: ";
    for (auto x : c_n) std::cout << x << " ";
    std::cout << "\n";
    std::cout << "d_n: ";
    for (auto x : d_n) std::cout << Index(x) << " ";
    std::cout << "\n";
    std::cout << "x_b: ";
    for (auto x : x_b) std::cout << x << " ";
    std::cout << "\n";
}

void DualSimplex::Check() {
    {  // B xb + N xn = 0
        DenseVector tmp(m, 0);
        for (Index ic = 0; ic < m; ic++) {
            Index ib = basis.Basis()[ic];
            auto a = ib < n ? model_.GetCol(ib) : SparseVector::UnitVector(m, ib - n);
            for (SvIterator el(a); el; ++el) tmp[el.index()] += el.value() * x_b[ic];
        }
        for (Index iv = 0; iv < n; iv++) {
            Index inb = basis.NonBasis()[iv];
            auto a = inb < n ? model_.GetCol(inb) : SparseVector::UnitVector(m, inb - n);
            for (SvIterator el(a); el; ++el) tmp[el.index()] += el.value() * GetXnValue(iv);
        }

        Scalar max_err = 0;
        for (Index ic = 0; ic < m; ic++) {
            max_err = std::max(max_err, tmp[ic]);
        }
        if (!IsZero(max_err)) {
            printf("DS check: LinSys max err: %g\n", max_err);
        }
    }

    {  // Dual feas
        Scalar max_err = 0;
        Index iv_worst = -1;
        for (Index iv = 0; iv < n; iv++) {
            auto err = -d_n[iv] * c_n[iv];
            if (err > max_err) {
                err = max_err;
                iv_worst = iv;
            }
        }
        if (!IsZero(max_err)) {
            printf("DS check: Dual infeas: v%d: d_n = %d, c_n = %g\n", iv_worst, d_n[iv_worst],
                   c_n[iv_worst]);
        }
    }

    {  // Objective
        Scalar y = sol.y;
        RefreshSolution();
        std::swap(y, sol.y);
        if (std::abs(y - sol.y) > kEpsZero * std::max(1., std::abs(y))) {
            printf("DS objective diverged: y=%5g, shall be %5g\n", sol.y, y);
        }
    }
}

}  // namespace reshala
