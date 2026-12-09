#ifndef VINA_TRIAL_BOUNDS_H
#define VINA_TRIAL_BOUNDS_H

#include <cfenv>
#include <cfloat>

#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__) && __GCC_IEC_559 >= 2 && \
    !defined(__FMA__) && !defined(__FMA4__) && !defined(__FAST_MATH__) && \
    __FINITE_MATH_ONLY__ == 0 && FLT_EVAL_METHOD == 0
#define VINA_STRICT_X86_FP 1
#include <pmmintrin.h>

inline bool trial_bounds_supported() {
    const unsigned mode_mask = _MM_ROUND_MASK | _MM_FLUSH_ZERO_MASK | _MM_DENORMALS_ZERO_MASK | _MM_MASK_MASK;
    return (_mm_getcsr() & mode_mask) == _MM_MASK_MASK && std::fegetround() == FE_TONEAREST;
}
#else
#define VINA_STRICT_X86_FP 0
inline bool trial_bounds_supported() { return false; }
#endif

#endif
