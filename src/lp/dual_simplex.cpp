#include "reshala/lp/dual_simplex.h"

#include "reshala/milp/mip_tracker.h"

namespace reshala {

void DualSimplex::SetModel(MilpModel& model) {
    basis = LpBasis(model.GetNCons(), model.GetNVars());
    SetModelImpl(model);
}

void DualSimplex::SetModel(MilpModel& model, const LpBasis& new_basis) {
    basis = new_basis;
    SetModelImpl(model);
}

void DualSimplex::SetModelImpl(MilpModel& model) {
    model_orig_ = &model;
    model_ = model;
    m = model_.GetNCons();
    n = model_.GetNVars();

    c_n.resize(n);
    x_b.resize(m);
    e_p.resize(m);
    w_dse.resize(m, 1.);
    tau.resize(m);
    a_p.resize(n);
    a_q.resize(m);
    d_n.resize(n);

    scaling.ScaleModel(model_);
    model_.AddSlacks();
    lina = Lina(model_.GetAc(), model_.GetAr(), &basis);

    iv_leaving = iv_entering = -1;

    Rebuild(RebuildCause::kInit);
}

void DualSimplex::ResetBasis() {
    basis = LpBasis(m, n);
    Rebuild(RebuildCause::kInit);
}

Solution DualSimplex::Solve() {
    sol.status = LpStatus::kUnknown;
    Scalar cutoff = ctx_.GetMip().GetCutoff();
    RebuildCause rebuild_cause = RebuildCause::kHz;

    while (true) {
        while (true) {
            stats.n_iter += 1;
            Chuzr();
            if (iv_leaving < 0) {
                rebuild_cause = RebuildCause::kMbOpt;
                break;
            }
            // std::cout << "Leaving: " << iv_leaving << " (" << basis.Basis()[iv_leaving]
            //           << "), pinf: " << primal_infeasibility << "\n";

            Btran();
            Price();

            Chuzc();
            if (iv_entering < 0) {
                rebuild_cause = RebuildCause::kMbInf;
                break;
            }
            // std::cout << "Entering: " << iv_entering << " (" << basis.NonBasis()[iv_entering]
            //           << "), a_pq: " << a_pq << "\n";

            Ftran();

            {
                auto a_pq_bt = a_p[iv_entering];
                auto a_pq_ft = a_q[iv_leaving];
                if (std::abs(a_pq_bt - a_pq_ft) > kApqRelAccuracy * (1 + std::abs(a_pq_ft))) {
                    // std::cerr << "a_pq diverged: " << a_pq_bt << " vs " << a_pq_ft << "\n";
                    stats.num_issues[NumIssue::kApq]++;
                    rebuild_cause = RebuildCause::kNumIssue;
                    break;
                }
            }

            basis.Swap(iv_leaving, iv_entering);

            if (lina.GetAge() >= kMaxLinaAge) {
                rebuild_cause = RebuildCause::kAge;
                break;
            }

            auto upd_res = Update();
            if (!upd_res) {
                rebuild_cause = RebuildCause::kNumIssue;
                break;
            }
        }

        {
            if (IsFresh()) {
                if (rebuild_cause == RebuildCause::kMbOpt) {
                    sol.status = LpStatus::kOptimal;
                    break;
                }
                if (rebuild_cause == RebuildCause::kMbInf) {
                    sol.status = LpStatus::kInfeasible;
                    break;
                }
                if (sol.y >= cutoff) {
                    stats.n_dropped++;
                    sol.status = LpStatus::kDropped;
                    break;
                }
            }
        }

        auto rebuild_res = Rebuild(rebuild_cause);
        if (!rebuild_res) {
            // std::cerr << "Aborting DS\n";
            stats.num_issues[NumIssue::kDegenBasis]++;
            stats.n_aborted++;
            sol.status = LpStatus::kInfeasible;
            break;
        }
    }

    if (sol.status == LpStatus::kOptimal) {
        RefreshSolution();
        model_orig_->PrepareSolution(sol);
    } else {
        sol.y = kInf;
    }

    return sol;
}

void DualSimplex::Btran() {
    e_p.assign(m, 0.0);
    lina.Btran(SparseVector::UnitVector(m, iv_leaving), e_p);
}

void DualSimplex::Price() { MulNLeft(e_p, a_p); }

void DualSimplex::Ftran() {
    lina.Ftran(model_.GetCol(basis.NonBasis()[iv_entering]), a_q);
    lina.Ftran(e_p, tau);
}

void DualSimplex::GetBasicRow(Index ic, DenseVector& res) const {
    DenseVector e(m, 0.0);
    lina.Btran(SparseVector::UnitVector(m, ic), e);  // Btran
    MulNLeft(e, res);                                // Price
}

}  // namespace reshala
