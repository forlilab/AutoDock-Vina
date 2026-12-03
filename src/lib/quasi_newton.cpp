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
#include "cache.h"
#include "bfgs.h"


template<bool DeferGradient>
struct quasi_newton_aux {
    model* m;
    const precalculate_byatom* p;
    const igrid* ig;
    const vec v;

    quasi_newton_aux(model* m_, const precalculate_byatom* p_, const igrid* ig_, const vec& v_) : m(m_), p(p_), ig(ig_), v(v_) {}
    
    fl operator()(const conf& c, change& g) {
        return evaluate_trial(c, g, false);
    }

    fl evaluate_trial(const conf& c, change& g, bool allow_energy_only) {
        m->set(c);
        if (DeferGradient && allow_energy_only)
            return m->eval_grid_energy(*p, static_cast<const cache&>(*ig), v);
        return m->eval_deriv(*p, *ig, v, g);
    }

    void complete_trial(change& g, bool allow_energy_only) {
        if (DeferGradient && allow_energy_only)
            m->eval_deriv(*p, *ig, v, g);
    }
};

void quasi_newton::operator()(model& m, const precalculate_byatom& p, const igrid& ig, output_type& out, change& g, const vec& v, int& evalcount) const { // g must have correct size
    // Only the built-in map scorer guarantees matching energies and resets movable forces.
    fl res;
    if (m.num_ligands() == 1 && !m.has_inflexible_pair_forces() && typeid(ig) == typeid(cache)) {
        quasi_newton_aux<true> aux(&m, &p, &ig, v);
        res = bfgs(aux, out.c, g, max_steps, average_required_improvement, 10, evalcount);
    } else {
        quasi_newton_aux<false> aux(&m, &p, &ig, v);
        res = bfgs(aux, out.c, g, max_steps, average_required_improvement, 10, evalcount);
    }

    // Update model a last time after optimization
    m.set(out.c);
    out.e = res;
}
