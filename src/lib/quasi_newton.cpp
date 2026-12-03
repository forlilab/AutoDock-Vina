/*

   Copyright (c) 2006-2010, The Scripps Research Institute

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.

   Author: Dr. Oleg Trott <ot14@columbia.edu>, 
           The Olson Lab, 
           The Scripps Research Institute

*/

#include <typeinfo>

#include "quasi_newton.h"
#include "ad4cache.h"
#include "bfgs.h"
#include "precalculate.h"
#include "trial_bounds.h"


struct quasi_newton_aux {
    model* m;
    const precalculate_byatom* p;
    const igrid* ig;
    const vec v;

    quasi_newton_aux(model* m_, const precalculate_byatom* p_, const igrid* ig_, const vec& v_) : m(m_), p(p_), ig(ig_), v(v_) {}
    
    fl operator()(const conf& c, change& g) {
        // Before evaluating conf, we have to update model
        m->set(c);
        const fl tmp = m->eval_deriv(*p, *ig, v, g);
        return tmp;
    }

};

#if VINA_STRICT_X86_FP
struct evaluate_ad4_trial {
    const ad4cache& maps;
    const std::vector<ad4cache::trial_atom>& map_bounds;
    const flv& pair_bounds;

    fl operator()(quasi_newton_aux& f, const conf& c, change& g, const trial_budget& budget) const {
        if (!budget.can_reject || !std::isfinite(budget.start) || !std::isfinite(budget.armijo_rhs))
            return f(c, g);

        f.m->set(c);
        const auto rejects = [&](fl energy) {
            for (fl lower : pair_bounds) energy += lower;
            return std::isfinite(energy) && energy - budget.start >= budget.armijo_rhs;
        };
        if (!map_bounds.empty() && rejects(maps.trial_energy_lower_bound(*f.m, map_bounds)))
            return std::numeric_limits<fl>::infinity();

        // A failed retry needs only the score. An accepted trial still needs
        // the original score and gradient to update BFGS.
        if (budget.energy_only) {
            const fl grid_energy = maps.eval_search_energy(*f.m, f.v[1]);
            if (rejects(grid_energy)) return std::numeric_limits<fl>::infinity();
            const fl energy = f.m->eval_smooth_energy(*f.p, grid_energy, f.v);
            if (!(energy - budget.start < budget.armijo_rhs)) return energy;
        }
        return f.m->eval_deriv(*f.p, maps, f.v, g);
    }
};
#endif

void quasi_newton::operator()(model& m, const precalculate_byatom& p, const igrid& ig, output_type& out, change& g, const vec& v, int& evalcount) const { // g must have correct size
    quasi_newton_aux aux(&m, &p, &ig, v);
    fl res;
#if VINA_STRICT_X86_FP
    flv pair_bounds;
    if (typeid(ig) == typeid(ad4cache) && p.has_energy_lower_bounds() &&
        v[0] >= 0 && v[0] <= max_fl && v[1] >= 0 && v[1] <= max_fl &&
        v[2] >= 0 && v[2] <= max_fl && trial_bounds_supported() &&
        m.pair_energy_lower_bounds(p, pair_bounds)) {
        const auto& maps = static_cast<const ad4cache&>(ig);
        const auto map_bounds = maps.prepare_trial_bounds(m);
        const evaluate_ad4_trial evaluate_trial{maps, map_bounds, pair_bounds};
        res = bfgs_with_trials(aux, out.c, g, max_steps, average_required_improvement, 10, evalcount, evaluate_trial);
    } else
#endif
    {
        res = bfgs(aux, out.c, g, max_steps, average_required_improvement, 10, evalcount);
    }

    // Update model a last time after optimization
    m.set(out.c);
    out.e = res;
}
