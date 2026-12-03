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
        if (!budget.can_reject || map_bounds.empty() ||
            !std::isfinite(budget.start) || !std::isfinite(budget.armijo_rhs))
            return f(c, g);

        f.m->set(c);
        fl lower = maps.trial_energy_lower_bound(*f.m, map_bounds);
        for (fl pair_lower : pair_bounds) lower += pair_lower;
        if (std::isfinite(lower) && lower - budget.start >= budget.armijo_rhs)
            return std::numeric_limits<fl>::infinity();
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
