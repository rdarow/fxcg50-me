# MEFX: mechanical engineering formulas for the Casio fx-CG50 (MicroPython).
# Copy this one file to the calculator (USB, mass-storage mode), open the Python app, run mefx.py.
# Pure functions live at the top so they can be tested on a computer; the menu is at the bottom.
# Units are whatever you put in, consistently (SI recommended). Robert Arowojolu, MIT licence.
from math import pi, sqrt, log, exp, sin, cos, atan, atan2, degrees, radians, log10

# ---------------------------------------------------------------- beams (Shigley Table A-9)
def cant_end(F, L, E, I):
    """Cantilever, end load F. Returns (max deflection, max moment)."""
    return F * L ** 3 / (3 * E * I), F * L

def cant_udl(w, L, E, I):
    """Cantilever, uniform load w per length."""
    return w * L ** 4 / (8 * E * I), w * L * L / 2

def ss_center(F, L, E, I):
    """Simply supported, centre load F."""
    return F * L ** 3 / (48 * E * I), F * L / 4

def ss_udl(w, L, E, I):
    """Simply supported, uniform load w."""
    return 5 * w * L ** 4 / (384 * E * I), w * L * L / 8

def I_rect(b, h):
    return b * h ** 3 / 12

def I_circ(d):
    return pi * d ** 4 / 64

def I_tube(do, di):
    return pi * (do ** 4 - di ** 4) / 64

def bend_stress(M, c, I):
    return M * c / I

# ---------------------------------------------------------------- stress
def mohr(sx, sy, txy):
    """Principal stresses (s1, s2), max in-plane shear, angle to s1 in degrees."""
    c = (sx + sy) / 2
    r = sqrt(((sx - sy) / 2) ** 2 + txy ** 2)
    return c + r, c - r, r, degrees(0.5 * atan2(2 * txy, sx - sy))

def von_mises(sx, sy, txy):
    return sqrt(sx * sx - sx * sy + sy * sy + 3 * txy * txy)

def fos_distortion(sx, sy, txy, Sy):
    return Sy / von_mises(sx, sy, txy)

def shaft_torsion(T, d):
    """Max shear stress in a solid round shaft."""
    return 16 * T / (pi * d ** 3)

def shaft_power(P, rpm):
    """Torque from power (W) and speed (rpm), N*m."""
    return P / (rpm * 2 * pi / 60)

def euler_buckle(E, I, L, K):
    """Critical load; K = 2 fixed-free, 1 pinned, 0.7 fixed-pinned, 0.5 fixed-fixed."""
    return pi ** 2 * E * I / (K * L) ** 2

# ---------------------------------------------------------------- fatigue (Shigley ch.6)
def marin_endurance(Sut, ka, kb, kc, kd, ke):
    Se_p = 0.5 * Sut if Sut <= 1400 else 700.0   # MPa
    return ka * kb * kc * kd * ke * Se_p

def surface_ka(Sut, finish):
    """finish: 0 ground, 1 machined/cold-drawn, 2 hot-rolled, 3 as-forged (Sut in MPa)."""
    a, b = ((1.58, -0.085), (4.51, -0.265), (57.7, -0.718), (272.0, -0.995))[finish]
    return a * Sut ** b

def goodman_fos(sa, sm, Se, Sut):
    return 1 / (sa / Se + sm / Sut)

# ---------------------------------------------------------------- bearings (Shigley ch.11)
def bearing_C10(Fd, Ld_rev, R, ball=True, af=1.0, x0=0.02, theta=4.459, b=1.483, L10=1e6):
    """Catalog C10 needed for design load Fd, design life Ld_rev revolutions, reliability R."""
    a = 3.0 if ball else 10.0 / 3.0
    xd = Ld_rev / L10
    return af * Fd * (xd / (x0 + (theta - x0) * log(1 / R) ** (1 / b))) ** (1 / a)

def bearing_life_hours(C10, P, rpm, ball=True):
    a = 3.0 if ball else 10.0 / 3.0
    return (C10 / P) ** a * 1e6 / (60 * rpm)

# ---------------------------------------------------------------- springs (helical compression)
def spring_rate(G, d, D, Na):
    return d ** 4 * G / (8 * D ** 3 * Na)

def spring_stress(F, D, d):
    """Max shear with the Bergstrasser factor."""
    C = D / d
    Kb = (4 * C + 2) / (4 * C - 3)
    return Kb * 8 * F * D / (pi * d ** 3)

# ---------------------------------------------------------------- heat transfer (Incropera)
def cond_wall(k, A, dT, L):
    return k * A * dT / L

def cond_cyl(k, L, Ti, To, ri, ro):
    return 2 * pi * k * L * (Ti - To) / log(ro / ri)

def conv(h, A, dT):
    return h * A * dT

def rad(eps, A, Ts, Tsur):
    """Net radiation, temperatures in kelvin."""
    return eps * 5.670e-8 * A * (Ts ** 4 - Tsur ** 4)

def fin_adiabatic(h, P, k, Ac, L, theta_b):
    """Heat rate and efficiency of a fin with an adiabatic tip."""
    m = sqrt(h * P / (k * Ac))
    M = sqrt(h * P * k * Ac) * theta_b
    q = M * _tanh(m * L)
    return q, q / (h * P * L * theta_b)

def lumped_tau(rho, c, V, h, As):
    return rho * c * V / (h * As)

def lumped_T(t, Ti, Tinf, tau):
    return Tinf + (Ti - Tinf) * exp(-t / tau)

def biot(h, Lc, k):
    return h * Lc / k

def lmtd(dT1, dT2):
    return dT1 if abs(dT1 - dT2) < 1e-12 else (dT1 - dT2) / log(dT1 / dT2)

def _tanh(x):
    e = exp(-2 * abs(x))
    t = (1 - e) / (1 + e)
    return t if x >= 0 else -t

# ---------------------------------------------------------------- fluids
def reynolds(rho, V, D, mu):
    return rho * V * D / mu

def colebrook(Re, eps_D):
    """Darcy friction factor (laminar 64/Re below 2300)."""
    if Re < 2300:
        return 64 / Re
    f = (-1.8 * log10((eps_D / 3.7) ** 1.11 + 6.9 / Re)) ** -2   # Haaland start
    for _ in range(30):
        f = (-2 * log10(eps_D / 3.7 + 2.51 / (Re * sqrt(f)))) ** -2
    return f

def head_loss(f, L, D, V, g=9.81):
    return f * L / D * V * V / (2 * g)

def dittus_boelter(Re, Pr, heating=True):
    return 0.023 * Re ** 0.8 * Pr ** (0.4 if heating else 0.3)

# ---------------------------------------------------------------- quality / SPC
def cpk(mean, sd, lsl, usl):
    return min(usl - mean, mean - lsl) / (3 * sd)

def cp(sd, lsl, usl):
    return (usl - lsl) / (6 * sd)

def rpn(sev, occ, det):
    return sev * occ * det

def rss_stack(tols):
    return sqrt(sum(t * t for t in tols))

# ---------------------------------------------------------------- units
UNITS = (("in->mm", 25.4), ("lbf->N", 4.448222), ("psi->kPa", 6.894757), ("ksi->MPa", 6.894757),
         ("ft*lbf->N*m", 1.355818), ("hp->kW", 0.745700), ("BTU/h->W", 0.293071), ("lbm->kg", 0.4535924))

def f_to_c(f):
    return (f - 32) * 5 / 9

# ================================================================ calculator menu
def ask(p):
    while True:
        try:
            return float(input(p + "? "))
        except ValueError:
            print("number please")

def show(*pairs):
    for k, v in pairs:
        print(k + "=" + fmt(v))
    input("[EXE]")

def fmt(v):
    if isinstance(v, int):
        return str(v)
    a = abs(v)
    if a != 0 and (a < 1e-3 or a >= 1e6):
        return "%.4e" % v
    return "%.5g" % v

def pick(title, items):
    print("== " + title)
    for i, t in enumerate(items):
        print(str(i + 1) + " " + t)
    try:
        n = int(input("> "))
    except ValueError:
        return -1
    return n - 1

def m_beam():
    k = pick("BEAM", ["cant end F", "cant UDL w", "SS centre F", "SS UDL w", "I rect/circ"])
    if k == 4:
        j = pick("I", ["rect b h", "circle d", "tube do di"])
        if j == 0: show(("I", I_rect(ask("b"), ask("h"))))
        elif j == 1: show(("I", I_circ(ask("d"))))
        elif j == 2: show(("I", I_tube(ask("do"), ask("di"))))
        return
    f = (cant_end, cant_udl, ss_center, ss_udl)
    if 0 <= k < 4:
        load, L, E, I = ask("F" if k in (0, 2) else "w"), ask("L"), ask("E"), ask("I")
        y, M = f[k](load, L, E, I)
        c = ask("c (0 skip)")
        out = [("ymax", y), ("Mmax", M)]
        if c:
            out.append(("sigma", bend_stress(M, c, I)))
        show(*out)

def m_stress():
    k = pick("STRESS", ["Mohr/vonMises", "shaft torsion", "power->torque", "Euler buckling", "Goodman FoS"])
    if k == 0:
        sx, sy, t = ask("sx"), ask("sy"), ask("txy")
        s1, s2, tm, th = mohr(sx, sy, t)
        Sy = ask("Sy (0 skip)")
        out = [("s1", s1), ("s2", s2), ("tmax", tm), ("thp deg", th), ("svm", von_mises(sx, sy, t))]
        if Sy: out.append(("n", fos_distortion(sx, sy, t, Sy)))
        show(*out)
    elif k == 1: show(("tau", shaft_torsion(ask("T"), ask("d"))))
    elif k == 2: show(("T N*m", shaft_power(ask("P W"), ask("rpm"))))
    elif k == 3: show(("Pcr", euler_buckle(ask("E"), ask("I"), ask("L"), ask("K"))))
    elif k == 4:
        Sut = ask("Sut MPa")
        ka = surface_ka(Sut, int(ask("finish 0-3")))
        Se = marin_endurance(Sut, ka, ask("kb"), ask("kc"), ask("kd"), ask("ke"))
        show(("ka", ka), ("Se", Se), ("nf", goodman_fos(ask("sa"), ask("sm"), Se, Sut)))

def m_bearing():
    k = pick("BEARING", ["C10 needed", "life hours"])
    ball = pick("TYPE", ["ball", "roller"]) == 0
    if k == 0:
        L = ask("life h") * 60 * ask("rpm")
        show(("C10", bearing_C10(ask("Fd"), L, ask("R 0-1"), ball, ask("af"))))
    elif k == 1:
        show(("L10 h", bearing_life_hours(ask("C10"), ask("P"), ask("rpm"), ball)))

def m_spring():
    G, d, D, Na = ask("G"), ask("d"), ask("D"), ask("Na")
    F = ask("F (0 skip)")
    out = [("k", spring_rate(G, d, D, Na)), ("C", D / d)]
    if F: out.append(("tau", spring_stress(F, D, d)))
    show(*out)

def m_heat():
    k = pick("HEAT", ["wall cond", "cylinder cond", "convection", "radiation", "fin adiabatic", "lumped tau/T", "LMTD"])
    if k == 0: show(("q", cond_wall(ask("k"), ask("A"), ask("dT"), ask("L"))))
    elif k == 1: show(("q", cond_cyl(ask("k"), ask("L"), ask("Ti"), ask("To"), ask("ri"), ask("ro"))))
    elif k == 2: show(("q", conv(ask("h"), ask("A"), ask("dT"))))
    elif k == 3: show(("q", rad(ask("eps"), ask("A"), ask("Ts K"), ask("Tsur K"))))
    elif k == 4:
        q, eta = fin_adiabatic(ask("h"), ask("P"), ask("k"), ask("Ac"), ask("L"), ask("thetab"))
        show(("q", q), ("eta", eta))
    elif k == 5:
        tau = lumped_tau(ask("rho"), ask("c"), ask("V"), ask("h"), ask("As"))
        t = ask("t (0 skip)")
        out = [("tau", tau)]
        if t: out.append(("T", lumped_T(t, ask("Ti"), ask("Tinf"), tau)))
        show(*out)
    elif k == 6: show(("LMTD", lmtd(ask("dT1"), ask("dT2"))))

def m_fluid():
    k = pick("FLUIDS", ["Re + f + hL", "Dittus-Boelter"])
    if k == 0:
        rho, V, D, mu = ask("rho"), ask("V"), ask("D"), ask("mu")
        Re = reynolds(rho, V, D, mu)
        f = colebrook(Re, ask("eps/D"))
        L = ask("L (0 skip)")
        out = [("Re", Re), ("f", f)]
        if L: out.append(("hL m", head_loss(f, L, D, V)))
        show(*out)
    elif k == 1:
        show(("Nu", dittus_boelter(ask("Re"), ask("Pr"), pick("", ["heating", "cooling"]) == 0)))

def m_quality():
    k = pick("QUALITY", ["Cp/Cpk", "RPN", "RSS stack"])
    if k == 0:
        m, s, l, u = ask("mean"), ask("sd"), ask("LSL"), ask("USL")
        show(("Cp", cp(s, l, u)), ("Cpk", cpk(m, s, l, u)))
    elif k == 1: show(("RPN", rpn(int(ask("S")), int(ask("O")), int(ask("D")))))
    elif k == 2:
        n = int(ask("how many"))
        t = [ask("tol" + str(i + 1)) for i in range(n)]
        show(("RSS", rss_stack(t)), ("worst", sum(t)))

def m_units():
    names = [u[0] for u in UNITS] + ["F->C"]
    k = pick("UNITS", names)
    if 0 <= k < len(UNITS):
        v = ask(UNITS[k][0].split("->")[0])
        show((UNITS[k][0].split("->")[1], v * UNITS[k][1]))
    elif k == len(UNITS):
        show(("C", f_to_c(ask("F"))))

def main():
    menu = [("Beams", m_beam), ("Stress/Fatigue", m_stress), ("Bearings", m_bearing), ("Springs", m_spring),
            ("Heat transfer", m_heat), ("Fluids", m_fluid), ("Quality/SPC", m_quality), ("Units", m_units)]
    while True:
        k = pick("MEFX", [m[0] for m in menu] + ["Quit"])
        if k == len(menu):
            return
        if 0 <= k < len(menu):
            menu[k][1]()

if __name__ == "__main__":
    main()
