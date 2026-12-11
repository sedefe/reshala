#include "reshala/lp/dual_simplex.h"

namespace reshala {

void DualSimplex::Chuzc() {
    Scalar a_pj, c_j, ratio;
    iv_entering = -1;
    Scalar threshold = kInf;

    for (Index iv = 0; iv < n; iv++) {
        if (model_.GetType(basis.NonBasis()[iv]) == BndType::kFixed) continue;

        a_pj = a_p[iv] * (s_p * d_n[iv]);
        if (a_pj > kPivotTolerance) {
            c_j = c_n[iv] * d_n[iv];
            ratio = (c_j + kPivotTolerance) / a_pj;
            threshold = std::min(threshold, ratio);
        }
    }
    threshold = std::max(kEpsZero, threshold);  // Must be non-negative

    a_pq = kPivotTolerance;  // Чтобы ниже не сравнивать a_pj с kPivotTolerance
    for (Index iv = 0; iv < n; iv++) {
        if (model_.GetType(basis.NonBasis()[iv]) == BndType::kFixed) continue;

        a_pj = a_p[iv] * (s_p * d_n[iv]);
        if (a_pj > a_pq) {
            c_j = c_n[iv] * d_n[iv];
            ratio = c_j / a_pj;
            if (ratio <= threshold) {
                a_pq = a_pj;
                c_q = c_j;
                iv_entering = iv;
            }
        }
    }

    if (iv_entering >= 0) {
        // Shifting
        // if (c_q < 0) {
        //     Scalar delta_c = -c_q;
        //     c_q = 0;
        //     c_n[iv_entering] += d_n[iv_entering] * delta_c;
        //     // model_.GetObj().coefficients[basis.NonBasis()[iv_entering]] +=
        //     //     d_n[iv_entering] * delta_c;
        // }

        x_q = GetXnValue(iv_entering);
        theta_p = d_n[iv_entering] * primal_infeasibility / a_pq;
        theta_d = s_p * c_q / a_pq;

        {  // Possible BFRT
            Index i_nb = basis.NonBasis()[iv_entering];
            auto range = model_.GetBounds(i_nb).ri - model_.GetBounds(i_nb).le;
            if (StrongGt(primal_infeasibility, a_pq * range)) {
                stats.n_flippable++;
            }
        }
    }
}

}  // namespace reshala
