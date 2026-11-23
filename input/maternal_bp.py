from fetosim.model import simulate as S

import scipy


multipliers = [0.4, 0.5, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0, 4.0]
default = S.params()[S.IDX['M_RTISA']]


'''for m in multipliers:
    r = m * default
    try:
        P = S.params(M_RTISA=r)
        state = S.steady_state(P)
        pa = (S.maternal_pa(state, P))
        print(f"x{m:<4}  M_RTISA {r:.3f}  MAP {pa:.1f}")
    except RuntimeError:
        print("no ss")'''

def map_error(m, target):
    r = m * default
    P = S.params(M_RTISA=r)
    state = S.steady_state(P)
    pa = (S.maternal_pa(state, P))

    return pa - target

def rtisa_mult(target):
    if target < 61 or target > 131: raise ValueError("Invalid target")
    opt = scipy.optimize.brentq(map_error, 0.6, 4.0, args=(target,))
    return opt

def map_from_cuff(sbp, dbp):
    return dbp + (sbp - dbp)/3




