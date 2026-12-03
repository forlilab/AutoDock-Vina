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
#include "precalculate.h"
#include "cache.h"
#include "bfgs.h"
#include "trial_bounds.h"


template<bool DeferGradient>
struct quasi_newton_aux {
    model* m;
    const precalculate_byatom* p;
    const igrid* ig;
    const vec v;
    const bool use_bounds;
    const fl pair_lower_bound;
    const cache::trial_bounds grid_bounds;

    quasi_newton_aux(model* m_, const precalculate_byatom* p_, const igrid* ig_, const vec& v_)
        : m(m_), p(p_), ig(ig_), v(v_),
          use_bounds(DeferGradient && trial_bounds_supported()),
          pair_lower_bound(use_bounds && std::isfinite(v[0]) && v[0] >= 0
                               ? m->ligand_energy_lower_bound(*p)
                               : -std::numeric_limits<fl>::infinity()),
          grid_bounds(use_bounds && std::isfinite(pair_lower_bound) && std::isfinite(v[1]) && v[1] >= 0
                          ? static_cast<const cache&>(*ig).prepare_trial_bounds(*m)
                          : cache::trial_bounds{}) {}
    
    fl operator()(const conf& c, change& g) {
        m->set(c);
        return m->eval_deriv(*p, *ig, v, g);
    }

    fl evaluate_trial(const conf& c, change& g, const trial_budget& budget) {
        m->set(c);
        if (DeferGradient) {
            const auto& maps = static_cast<const cache&>(*ig);
            const bool can_prune = use_bounds && budget.can_prune &&
                                   std::isfinite(pair_lower_bound) && std::isfinite(budget.start);
            const fl rhs = can_prune ? budget.armijo_scale * budget.direction_dot : 0;
            const auto rejects = [&](fl grid_energy) {
                return std::isfinite(grid_energy) && (grid_energy + pair_lower_bound) - budget.start >= rhs;
            };
            if (can_prune && std::isfinite(rhs) && rejects(maps.trial_energy_lower_bound(*m, grid_bounds)))
                return std::numeric_limits<fl>::infinity();
            if (budget.energy_only) {
                const fl grid_energy = maps.eval(*m, v[1]);
                if (can_prune && std::isfinite(rhs) && rejects(grid_energy))
                    return std::numeric_limits<fl>::infinity();
                return m->eval_smooth_energy(*p, grid_energy, v);
            }
        }
        return m->eval_deriv(*p, *ig, v, g);
    }

    void complete_trial(change& g, bool allow_energy_only) {
        if (DeferGradient && allow_energy_only)
            m->eval_deriv(*p, *ig, v, g);
    }
};

#if VINA_STRICT_X86_FP
struct quasi_newton_ad4 {
    model& m;
    const precalculate_byatom& p;
    const ad4cache& maps;
    const vec& v;
    const std::vector<ad4cache::trial_atom> map_bounds;
    const flv& pair_bounds;

    fl operator()(const conf& c, change& g) {
        m.set(c);
        return m.eval_deriv(p, maps, v, g);
    }

    fl evaluate_trial(const conf& c, change& g, const trial_budget& budget) {
        const fl rhs = budget.armijo_scale * budget.direction_dot;
        if (!budget.can_prune || !std::isfinite(budget.start) || !std::isfinite(rhs))
            return (*this)(c, g);

        m.set(c);
        const auto rejects = [&](fl lower) {
            for (fl pair_lower : pair_bounds) lower += pair_lower;
            return std::isfinite(lower) && lower - budget.start >= rhs;
        };
        if (!map_bounds.empty() && rejects(maps.trial_energy_lower_bound(m, map_bounds)))
            return std::numeric_limits<fl>::infinity();

        if (budget.energy_only) {
            const fl grid_energy = maps.eval_search_energy(m, v[1]);
            if (rejects(grid_energy)) return std::numeric_limits<fl>::infinity();

            // An accepted retry still produces the full score and gradient.
            const fl energy = m.eval_smooth_energy(p, grid_energy, v);
            if (!(energy - budget.start < rhs)) return energy;
        }
        return m.eval_deriv(p, maps, v, g);
    }
};
#endif

void quasi_newton::operator()(model& m, const precalculate_byatom& p, const igrid& ig, output_type& out, change& g, const vec& v, int& evalcount) const { // g must have correct size
    // Only the built-in map scorer guarantees matching energies and resets movable forces.
    fl res;
    if (m.num_ligands() == 1 && !m.has_inflexible_pair_forces() && typeid(ig) == typeid(cache)) {
        quasi_newton_aux<true> aux(&m, &p, &ig, v);
        res = bfgs(aux, out.c, g, max_steps, average_required_improvement, 10, evalcount);
    }
#if VINA_STRICT_X86_FP
    else if (typeid(ig) == typeid(ad4cache) && p.has_energy_lower_bounds() &&
             v[0] >= 0 && v[0] <= max_fl && v[1] >= 0 && v[1] <= max_fl &&
             v[2] >= 0 && v[2] <= max_fl && trial_bounds_supported()) {
        const auto& maps = static_cast<const ad4cache&>(ig);
        flv pair_bounds;
        if (m.pair_energy_lower_bounds(p, pair_bounds)) {
            quasi_newton_ad4 aux{m, p, maps, v, maps.prepare_trial_bounds(m), pair_bounds};
            res = bfgs(aux, out.c, g, max_steps, average_required_improvement, 10, evalcount);
        } else {
            quasi_newton_aux<false> aux(&m, &p, &ig, v);
            res = bfgs(aux, out.c, g, max_steps, average_required_improvement, 10, evalcount);
        }
    }
#endif
    else {
        quasi_newton_aux<false> aux(&m, &p, &ig, v);
        res = bfgs(aux, out.c, g, max_steps, average_required_improvement, 10, evalcount);
    }

    // Update model a last time after optimization
    m.set(out.c);
    out.e = res;
}
