"""Checks of the maternal blood pressure calibration (input/maternal_bp.py)"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))   

from fetosim.input import maternal_bp as BP  # noqa: E402
from fetosim.model import simulate as S  # noqa: E402

R0 = S.params()[S.IDX['M_RTISA']]                               


def resting_map(mult):
    P = S.params(M_RTISA=mult * R0)
    return S.maternal_pa(S.steady_state(P), P)


def test_map_formula():
    assert abs(BP.map_from_cuff(120, 80) - 93.333) < 1e-3 and abs(BP.map_from_cuff(140, 90) - 106.667) < 1e-3


def test_default_unchanged():
    """Jongen's mother still sits at 80.3 mmHg."""
    assert R0 == 0.67 and abs(resting_map(1.0) - 80.344) < 0.01


def test_calibration_hits_target():
    """Rerun the model with the calibrated multiplier and measure, for a normal and a hypertensive mother."""
    for target in (85, 115):
        assert abs(resting_map(BP.rtisa_mult(target)) - target) < 0.05


def test_higher_pressure_needs_more_resistance():
    assert BP.rtisa_mult(85) < BP.rtisa_mult(100) < BP.rtisa_mult(115)


def test_out_of_range_raises():
    """Beyond about 62-131 mmHg there is no multiplier in [0.6, 4]; the range check must fire before brentq's own error."""
    try:
        BP.rtisa_mult(140)
    except ValueError as e:
        assert 'different signs' not in str(e)
    else:
        raise AssertionError('no error for MAP 140')


if __name__ == '__main__':
    for name, f in list(globals().items()):
        if name.startswith('test_'):
            f(); print('ok', name)