#include "reshala/milp/mip_tracker.h"

namespace reshala {

bool MipTracker::TestPrimal(const Solution& sol) {
    if (sol.status != LpStatus::kOptimal) return false;
    if (best_sol_.y <= sol.y) return false;
    if (!model_.IsIntegerFeasible(sol.x)) return false;

    best_sol_ = sol;
    Recalc();

    return true;
}

}  // namespace reshala
