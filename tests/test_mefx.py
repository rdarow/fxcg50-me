"""Checks against published worked examples and closed-form identities."""
import builtins
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "calc"))
import mefx as m  # noqa: E402


def close(a, b, rel=1e-3):
    return a == pytest.approx(b, rel=rel)


def test_beams_match_table_a9():
    # cantilever end load: y = FL^3/3EI
    y, M = m.cant_end(1000, 2.0, 200e9, 8e-6)
    assert close(y, 1000 * 8 / (3 * 200e9 * 8e-6)) and M == 2000
    y, M = m.ss_udl(1000, 4.0, 200e9, 8e-6)
    assert close(y, 5 * 1000 * 256 / (384 * 200e9 * 8e-6)) and M == 2000
    assert close(m.I_rect(0.05, 0.1), 0.05 * 0.001 / 12)
    assert close(m.I_tube(0.05, 0.0), m.I_circ(0.05))


def test_mohr_shigley_example_3_4():
    # Shigley Ex. 3-4: sx=80, sy=0, txy=-50 MPa -> s1=104, s2=-24, tmax=64
    s1, s2, t, _ = m.mohr(80, 0, -50)
    assert close(s1, 104.03) and close(s2, -24.03) and close(t, 64.03)


def test_von_mises_pure_shear():
    assert close(m.von_mises(0, 0, 100), 100 * math.sqrt(3))


def test_euler_and_shaft():
    assert close(m.euler_buckle(200e9, 1e-8, 1.0, 1.0), math.pi ** 2 * 200e9 * 1e-8)
    assert close(m.shaft_torsion(100, 0.02), 16 * 100 / (math.pi * 0.02 ** 3))
    assert close(m.shaft_power(1000, 60 / (2 * math.pi)), 1000)


def test_surface_factor_shigley_example_6_3():
    # Shigley Ex. 6-3: Sut = 520 MPa machined -> ka = 0.860
    assert m.surface_ka(520, 1) == pytest.approx(0.860, abs=0.002)


def test_bearing_reliability_reduces_to_l10():
    # at R = 0.90 the Weibull term is ~1, so C10 = af*Fd*xD^(1/a) (Shigley eq. 11-9 vs 11-10)
    xd = 30000 * 60 * 500 / 1e6
    assert m.bearing_C10(2.0, xd * 1e6, 0.90, True, 1.0) == pytest.approx(2.0 * xd ** (1 / 3), rel=0.003)
    # higher reliability needs a bigger bearing; rollers use a = 10/3
    assert m.bearing_C10(2.0, xd * 1e6, 0.99) > m.bearing_C10(2.0, xd * 1e6, 0.90)
    assert m.bearing_C10(2.0, xd * 1e6, 0.90, False) == pytest.approx(2.0 * xd ** 0.3, rel=0.003)


def test_bearing_life_roundtrip():
    h = m.bearing_life_hours(30.0, 3.0, 1000, ball=True)
    assert close(h, 1000 * 1e6 / 60000)


def test_spring():
    assert close(m.spring_rate(79.3e9, 0.002, 0.02, 10), 0.002 ** 4 * 79.3e9 / (8 * 0.02 ** 3 * 10))
    assert m.spring_stress(10, 0.02, 0.002) > 8 * 10 * 0.02 / (math.pi * 0.002 ** 3)


def test_heat_transfer():
    assert close(m.cond_wall(1.7, 1, 1400 - 1150, 0.15), 2833.3)          # Incropera Ex. 1.1
    q, eta = m.fin_adiabatic(100, 0.02, 200, 1e-5, 0.05, 50)
    assert 0 < eta < 1 and q > 0
    assert close(m.lumped_T(1e9, 100, 20, 5), 20)
    assert close(m.lmtd(10, 10), 10) and close(m.lmtd(30, 10), 20 / math.log(3))
    assert close(m._tanh(0.7), math.tanh(0.7)) and close(m._tanh(-2), math.tanh(-2))


def test_fluids_moody():
    assert m.colebrook(1000, 0) == pytest.approx(0.064)
    # smooth pipe, Re=1e5 -> f ~ 0.0180 (Moody)
    assert m.colebrook(1e5, 0) == pytest.approx(0.0180, rel=0.01)
    assert close(m.head_loss(0.02, 100, 0.1, 2), 0.02 * 1000 * 4 / (2 * 9.81))


def test_quality():
    assert close(m.cp(0.01, 9.97, 10.03), 1.0)
    assert close(m.cpk(10.01, 0.01, 9.97, 10.03), 0.6667)
    assert m.rpn(8, 4, 3) == 96
    assert close(m.rss_stack([0.03, 0.04]), 0.05)


def test_units():
    assert close(dict(m.UNITS)["in->mm"], 25.4) and close(m.f_to_c(212), 100)


def test_menu_runs_end_to_end(monkeypatch, capsys):
    # Stress -> Mohr: sx=80 sy=0 txy=-50 Sy=0 -> continue -> quit
    keys = iter(["2", "1", "80", "0", "-50", "0", "", "9"])
    monkeypatch.setattr(builtins, "input", lambda p="": next(keys))
    m.main()
    out = capsys.readouterr().out
    assert "s1=104.03" in out and "svm=" in out


def test_calculator_safe_subset():
    """The fx-CG50 runs MicroPython 1.9: no f-strings, no walrus, only math imports, file name <= 8 chars."""
    src = (Path(m.__file__)).read_text()
    import re
    assert not re.search(r"(?<![\w\"'])f[\"'][^,)]", src) and ":=" not in src
    imports = [l for l in src.splitlines() if l.startswith(("import", "from"))]
    assert imports == ["from math import pi, sqrt, log, exp, sin, cos, atan, atan2, degrees, radians, log10"]
    assert len(Path(m.__file__).stem) <= 8
