#pragma once

#include <unordered_map>

#include "reshala/lina/lina.h"
#include "reshala/lp/scaling.h"
#include "reshala/model/milp_model.h"
#include "reshala/model/solution.h"
#include "reshala/reshala.h"

namespace reshala {

enum class RebuildCause { kHz = 0, kInit = 1, kAge = 2, kMbOpt = 3, kMbInf = 4, kNumIssue = 5 };
std::string RebuildCause2Str(RebuildCause cause);

struct DsState {
    DenseVector c_n;
    DenseVector x_b;
    std::vector<int8_t> d_n;

    LpBasis basis;
    Lina lina;
    Scalar y;
};

enum class NumIssue { kDegenBasis, kAbnormalCn, kApq, kUnknown };
std::string NumIssue2Str(NumIssue ni);
struct DsStats {
    Index n_iter = 0;
    Index n_dropped = 0;
    Index n_aborted = 0;
    std::unordered_map<NumIssue, Index> num_issues;
};
std::ostream& operator<<(std::ostream& os, const DsStats& stats);

class DualSimplex {
    const Scalar kPivotTolerance = 1e-6;
    const Index kMaxLinaAge = 50;
    const Scalar kApqRelAccuracy = 1e-3;
    const Scalar kMinDseWeight = 1e-4;

   public:
    DualSimplex(Reshala& ctx) : ctx_(ctx) {}
    void SetModel(MilpModel& model);
    void SetModel(MilpModel& model, const LpBasis& new_basis);
    void ResetBasis();
    Solution Solve();

    inline const DsStats& GetStats() const { return stats; }
    inline const LpBasis& GetBasis() const { return basis; }
    inline const Lina& GetLina() const { return lina; }
    inline const Scaling& GetScaling() const { return scaling; }

    DsState Store() const;
    void Restore(const DsState& state);

    void SetDomain(const Domain& domain) {
        model_orig_->SetDomain(domain);
        for (Index iv = 0; iv < domain.Size(); iv++) {
            SetBounds(iv, domain.GetBounds(iv));
        }
    }
    inline void SetBounds(Index iv, const Bounds& bnd) {
        model_orig_->SetBounds(iv, bnd);
        model_.SetBounds(
            iv, {std::ldexp(bnd.le, scaling.col[iv]), std::ldexp(bnd.ri, scaling.col[iv])});
    }

    void GetBasicRow(Index ic, DenseVector& res) const;

    inline bool IsFresh() const { return n_updates_ == 0; }

   private:
    Reshala& ctx_;

    MilpModel* model_orig_;
    MilpModel model_;  // Scaled
    Scaling scaling;

    DsStats stats;

    Index m, n;
    LpBasis basis;

    Solution sol;

    DenseVector c_n;
    DenseVector x_b;
    DenseVector e_p;
    DenseVector w_dse;
    DenseVector tau;
    DenseVector a_p;
    DenseVector a_q;
    std::vector<int8_t> d_n;  // типы небазисных переменных

    int8_t s_p;
    Scalar primal_infeasibility;
    Scalar theta_p, theta_d;
    Scalar a_pq;
    Scalar c_q;
    Scalar x_q;

    Index iv_leaving, iv_entering;

    Lina lina;

    Index n_updates_;

    void SetModelImpl(MilpModel& model);
    void Init();
    void Chuzr();
    void Chuzc();
    void Btran();
    void Price();
    void Ftran();
    bool Update();
    bool Rebuild(RebuildCause cause);

    void RefreshSolution();

    Scalar GetXnValue(Index iv) const;
    void MulNLeft(const DenseVector& x, DenseVector& res) const;
    void MulNRight(const DenseVector& x, DenseVector& res) const;

    void DebugPrint();
};

}  // namespace reshala
