#!/usr/bin/env python3
"""Draw the two panels of Figure 1 of the paper "Uniform imaginary-axis
exclusion for a compacton pressure boundary problem".

Left panel:  F1(p, Omega) for 1e-2 <= Omega <= 1e2 (logarithmic axes).
Right panel: G(p, Omega^2) for 0 <= Omega^2 <= 4, with F1 = Omega^2 G.

Both functions are evaluated at the centre s = pi/2 from the Frobenius
series of the bounded branch at the left edge, using the recurrence of
Section 3.1 for F1 and the factorised system of Section 3.3 for G. The
sums are computed in binary64 arithmetic. Before the panels are drawn,
the values are compared with 40-digit evaluations of the same series, with
the five 75-digit values of F1 that the verifier records as regression
tests and, at Omega^2 = 0, with the closed form of G(p, 0) proved in
Section 3.3 of the paper. The curves illustrate the theorem; they are not
part of the interval certificate.

Usage, from the root of the repository:
    python3 repro/code/dcds_uniform_figure1.py [--outdir DIR]

Output: figure1_F1.pdf (left panel) and figure1_G.pdf (right panel), by
default in outputs/dcds_figure1, a folder that is not part of the deposit.
Requires numpy, mpmath and matplotlib (see repro/requirements.txt). The run
takes about fifteen seconds on a laptop.
"""
from __future__ import annotations

import argparse
import logging
from pathlib import Path

import mpmath as mp
import numpy as np

P_VALUES = ('1', '1.25', '1.5', '1.75', '2')
OMEGA = np.logspace(-2.0, 2.0, 321)
Z = np.linspace(0.0, 4.0, 201)
N_TERMS = 400
S_CENTRE = np.pi / 2
G_BOUND = 0.034749            # certified lower bound for G (Section 3.3)
OMEGA_SWITCH = 2.0            # junction of the factorised and direct series
OMEGA0_RANGE = (28.0, 48.0)   # thresholds Omega_0 of Table 1

# High-precision values of F1 recorded by the verifier as regression tests,
# truncated to 49 significant digits: (p, Omega, F1). Source:
# verification/dcds_uniform_v1_1_0/evidence_regenerated/symbolic_and_point_checks.json
RECORDED = (
    ('1', '2.025', '1.300087634806451778689946009088479008374485457485'),
    ('1.415', '2.05', '0.910306187625532872196202633086396701124101580929'),
    ('1.0025', '28', '453345.3244395232312725582650145003622361593162917'),
    ('1.705', '47.5', '1352210.303947891899400286829633355654799820243505'),
    ('1.995', '39.9', '169395.0616920466651681264047998648994987467360238'),
)

# Ordinal single-hue ramp (light to dark as p increases) and line styles,
# so that the five curves remain distinguishable in grey-scale print.
COLOURS = ('#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e')
STYLES = ('-', (0, (4.0, 1.6)), (0, (5.0, 1.5, 1.2, 1.5)), (0, (8.0, 2.2)), (0, (1.2, 1.3)))
GREY = '#666666'


# ----------------------------------------------------------------------------
# Taylor coefficients of g(s) = s cot s and h(s) = s^2 / sin^2 s = g - s g'
# ----------------------------------------------------------------------------
def taylor_gh(n_terms: int, dps: int | None = None):
    """Return the coefficients g_j and h_j = (1 - j) g_j, j = 0..n_terms.

    With dps=None the result is a pair of binary64 arrays; otherwise it is
    a pair of lists of mpmath numbers at the given precision.
    """
    with mp.workdps(dps or 30):
        g = [mp.mpf(0)] * (n_terms + 1)
        g[0] = mp.mpf(1)
        for m in range(1, n_terms // 2 + 1):
            g[2 * m] = (-1) ** m * mp.mpf(4) ** m * mp.bernoulli(2 * m) / mp.factorial(2 * m)
        h = [(1 - j) * g[j] for j in range(n_terms + 1)]
        if dps is None:
            return np.array([float(x) for x in g]), np.array([float(x) for x in h])
        return g, h


def constants(p):
    """K1 = 8/p^2 and K2 = 1 + 6/p, as in (3.2)."""
    return 8 / p ** 2, 1 + 6 / p


# ----------------------------------------------------------------------------
# Binary64 evaluation, vectorised over the frequency
# ----------------------------------------------------------------------------
def operator_terms(n, c, g, h, k1, k2):
    """The four operator terms of R_n in (3.6), for coefficient rows c[0..n-1]."""
    j = np.arange(1, n + 1)
    m = n - j
    r = k2 * ((g[j] * m * (m - 1)) @ c[m]) + k1 * ((h[j] * m) @ c[m])
    if n >= 2:
        j2 = np.arange(2, n + 1)
        r = r + (1 - k1) * (n - 2) * c[n - 2] + (k1 + k2) * (g[j2 - 2] @ c[n - j2])
    return r


def d_factor(n, p):
    return n * (n - 1 + 2 / p) * (n - 1 + 4 / p)


def centre_sums(coef):
    """Values at s = pi/2 of the series and of its derivative."""
    n = np.arange(coef.shape[0])
    powers = S_CENTRE ** n
    value = powers @ coef
    derivative = (n[1:] * powers[:-1]) @ coef[1:]
    tail = np.max(np.abs(coef[-10:] * powers[-10:, None]), axis=0)
    return value, derivative, tail


def f1_binary64(p, omega, g, h, n_terms=N_TERMS):
    """F1(p, Omega) from the recurrence (3.5)-(3.6) with Lambda = i Omega."""
    k1, k2 = constants(p)
    lam = 1j * np.asarray(omega, dtype=float)
    q = np.zeros((n_terms + 1, lam.size), dtype=complex)
    q[0] = 1.0
    for n in range(1, n_terms + 1):
        j = np.arange(1, n + 1)
        r = operator_terms(n, q, g, h, k1, k2) + 0.5 * k1 * lam * (h[j - 1] @ q[n - j])
        q[n] = -r / d_factor(n, p)
    value, derivative, tail = centre_sums(q)
    return (derivative * np.conj(value)).real, tail / np.abs(value)


def g_binary64(p, z, g, h, n_terms=N_TERMS):
    """G(p, Omega^2) from the factorised system (3.15)-(3.16), z = Omega^2."""
    k1, k2 = constants(p)
    z = np.asarray(z, dtype=float)
    qg = np.zeros(n_terms + 1)      # coefficients of q_g = -sin(s)/2
    for m in range((n_terms - 1) // 2 + 1):
        qg[2 * m + 1] = -0.5 * (-1) ** m * float(1 / mp.factorial(2 * m + 1))
    c = np.zeros((n_terms + 1, z.size))
    e = np.zeros((n_terms + 1, z.size))
    for n in range(1, n_terms + 1):
        j = np.arange(1, n + 1)
        source_c = 0.5 * k1 * (h[j - 1] @ (qg[n - j][:, None] + z * e[n - j]))
        source_e = -0.5 * k1 * (h[j - 1] @ c[n - j])
        c[n] = -(operator_terms(n, c, g, h, k1, k2) - source_c) / d_factor(n, p)
        e[n] = -(operator_terms(n, e, g, h, k1, k2) - source_e) / d_factor(n, p)
    cv, cd, _ = centre_sums(c)
    ev, ed, _ = centre_sums(e)
    return -cv + z * cv * cd - 0.5 * z * ed + z ** 2 * ev * ed


# ----------------------------------------------------------------------------
# Multiprecision evaluation of the same series, used only as a check
# ----------------------------------------------------------------------------
def f1_mp(p, omega, n_terms=300, dps=40):
    g, h = taylor_gh(n_terms, dps)
    with mp.workdps(dps):
        p = mp.mpf(p)
        lam = mp.mpc(0, mp.mpf(omega))
        k1, k2 = constants(p)
        q = [mp.mpc(1)] + [mp.mpc(0)] * n_terms
        for n in range(1, n_terms + 1):
            r = mp.mpc(0)
            for j in range(1, n + 1):
                m = n - j
                r += (k2 * g[j] * m * (m - 1) + k1 * h[j] * m + k1 * lam / 2 * h[j - 1]) * q[m]
                if j >= 2:
                    r += (k1 + k2) * g[j - 2] * q[m]
            if n >= 2:
                r += (1 - k1) * (n - 2) * q[n - 2]
            q[n] = -r / (n * (n - 1 + 2 / p) * (n - 1 + 4 / p))
        s = mp.pi / 2
        value = mp.fsum(q[n] * s ** n for n in range(n_terms + 1))
        derivative = mp.fsum(n * q[n] * s ** (n - 1) for n in range(1, n_terms + 1))
        return mp.re(derivative * mp.conj(value))


def g_mp(p, z, n_terms=200, dps=40):
    g, h = taylor_gh(n_terms, dps)
    with mp.workdps(dps):
        p = mp.mpf(p)
        z = mp.mpf(z)
        k1, k2 = constants(p)
        qg = [mp.mpf(0)] * (n_terms + 1)
        for m in range((n_terms - 1) // 2 + 1):
            qg[2 * m + 1] = -(-1) ** m / (2 * mp.factorial(2 * m + 1))
        c = [mp.mpf(0)] * (n_terms + 1)
        e = [mp.mpf(0)] * (n_terms + 1)

        def op(n, a):
            r = mp.mpf(0)
            for j in range(1, n + 1):
                m = n - j
                r += (k2 * g[j] * m * (m - 1) + k1 * h[j] * m) * a[m]
                if j >= 2:
                    r += (k1 + k2) * g[j - 2] * a[m]
            if n >= 2:
                r += (1 - k1) * (n - 2) * a[n - 2]
            return r

        for n in range(1, n_terms + 1):
            sc = k1 / 2 * mp.fsum(h[j - 1] * (qg[n - j] + z * e[n - j]) for j in range(1, n + 1))
            se = -k1 / 2 * mp.fsum(h[j - 1] * c[n - j] for j in range(1, n + 1))
            dn = n * (n - 1 + 2 / p) * (n - 1 + 4 / p)
            c[n] = -(op(n, c) - sc) / dn
            e[n] = -(op(n, e) - se) / dn
        s = mp.pi / 2
        cv = mp.fsum(c[n] * s ** n for n in range(n_terms + 1))
        cd = mp.fsum(n * c[n] * s ** (n - 1) for n in range(1, n_terms + 1))
        ev = mp.fsum(e[n] * s ** n for n in range(n_terms + 1))
        ed = mp.fsum(n * e[n] * s ** (n - 1) for n in range(1, n_terms + 1))
        return -cv + z * cv * cd - z * ed / 2 + z ** 2 * ev * ed


def g0_closed_form(p, dps=40):
    """G(p, 0) = (W(2/p) - W(4/p))/p with the Wallis integral
    W(a) = int_0^{pi/2} cos^a(theta) d theta = sqrt(pi) Gamma((a+1)/2) / (2 Gamma(a/2+1))."""
    with mp.workdps(dps):
        p = mp.mpf(p)

        def wallis(a):
            return mp.sqrt(mp.pi) * mp.gamma((a + 1) / 2) / (2 * mp.gamma(a / 2 + 1))

        return (wallis(2 / p) - wallis(4 / p)) / p


# ----------------------------------------------------------------------------
# Checks
# ----------------------------------------------------------------------------
def run_checks(g, h, curves_f1, curves_g):
    worst = 0.0
    print('Closed form of G(p, 0) (Section 3.3 of the paper):')
    for p in P_VALUES:
        ref = g0_closed_form(p)
        val = g_binary64(float(p), [0.0], g, h)
        rel = abs(val[0] - float(ref)) / float(ref)
        worst = max(worst, rel)
        print(f'  p={p:4s} G(p,0)={float(ref):.15e}  rel. diff {rel:.1e}')
    print('Recorded 75-digit values of F1 (verifier regression points):')
    for p, om, ref in RECORDED:
        val, _ = f1_binary64(float(p), [float(om)], g, h)
        rel = abs(val[0] - float(mp.mpf(ref))) / float(mp.mpf(ref))
        worst = max(worst, rel)
        print(f'  p={p:7s} Omega={om:6s} F1={val[0]:.15e}  rel. diff {rel:.1e}')
    print('40-digit evaluations of the same series:')
    for p in ('1', '1.5', '2'):
        for om in ('0.01', '0.3', '2', '10', '100'):
            ref = f1_mp(p, om)
            val, _ = f1_binary64(float(p), [float(om)], g, h)
            rel = abs(val[0] - float(ref)) / abs(float(ref))
            worst = max(worst, rel)
            print(f'  F1  p={p:4s} Omega={om:5s} {float(ref):.15e}  rel. diff {rel:.1e}')
        for z in ('0', '1', '4'):
            ref = g_mp(p, z)
            val = g_binary64(float(p), [float(z)], g, h)
            rel = abs(val[0] - float(ref)) / abs(float(ref))
            worst = max(worst, rel)
            print(f'  G   p={p:4s} z={z:5s}     {float(ref):.15e}  rel. diff {rel:.1e}')
    print('Consistency F1(p, Omega) = Omega^2 G(p, Omega^2) for 0.1 <= Omega <= 2:')
    om = np.linspace(0.1, 2.0, 40)
    for p in P_VALUES:
        f1, _ = f1_binary64(float(p), om, g, h)
        gg = g_binary64(float(p), om ** 2, g, h)
        rel = np.max(np.abs(f1 - om ** 2 * gg) / np.abs(f1))
        worst = max(worst, rel)
        print(f'  p={p:4s} max rel. diff {rel:.1e}')
    print(f'Largest relative difference in all checks: {worst:.1e}')
    for p in P_VALUES:
        f1, tail = curves_f1[p]
        gg = curves_g[p]
        assert np.all(f1 > 0) and np.all(gg > G_BOUND), p
        assert np.max(tail) < 1e-16, (p, np.max(tail))
        print(f'  p={p:4s} min F1={f1.min():.3e}  max F1={f1.max():.3e}  '
              f'G in [{gg.min():.5f}, {gg.max():.5f}]  last-term ratio {np.max(tail):.1e}')
    assert worst < 1e-10
    return worst


# ----------------------------------------------------------------------------
# Panels
# ----------------------------------------------------------------------------
def draw(curves_f1, curves_g, outdir: Path):
    import matplotlib
    matplotlib.use('Agg')
    logging.getLogger('fontTools').setLevel(logging.ERROR)
    import matplotlib.pyplot as plt
    from matplotlib.ticker import LogLocator, NullFormatter

    plt.rcParams.update({
        'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm',
        'axes.formatter.use_mathtext': True, 'axes.unicode_minus': False,
        'font.size': 8, 'axes.labelsize': 8.5, 'xtick.labelsize': 7.5,
        'ytick.labelsize': 7.5, 'legend.fontsize': 7.5,
        'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
        'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4,
        'xtick.major.size': 3.0, 'ytick.major.size': 3.0,
        'xtick.minor.size': 1.6, 'ytick.minor.size': 1.6,
        'xtick.direction': 'in', 'ytick.direction': 'in',
        'xtick.top': True, 'ytick.right': True,
        'pdf.fonttype': 42, 'savefig.dpi': 600,
    })
    size = (2.45, 2.1)
    box = [0.205, 0.175, 0.765, 0.79]
    labels = [f'$p={p}$' for p in P_VALUES]

    fig = plt.figure(figsize=size)
    ax = fig.add_axes(box)
    ax.axvspan(*OMEGA0_RANGE, color='#ececec', lw=0, zorder=0)
    ax.axvline(OMEGA_SWITCH, color=GREY, lw=0.6, ls=(0, (1.0, 1.8)), zorder=1)
    for p, colour, style, label in zip(P_VALUES, COLOURS, STYLES, labels):
        ax.loglog(OMEGA, curves_f1[p][0], color=colour, ls=style, lw=1.15, label=label, zorder=2)
    ax.set_xlim(OMEGA[0], OMEGA[-1])
    ax.set_ylim(1e-6, 1e12)
    ax.set_yticks([1e-6, 1e-3, 1e0, 1e3, 1e6, 1e9, 1e12])
    ax.yaxis.set_major_formatter(matplotlib.ticker.LogFormatterMathtext())
    ax.yaxis.set_minor_locator(LogLocator(base=10, numticks=30, subs=(1.0,)))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xticks([1e-2, 1e-1, 1e0, 1e1, 1e2])
    ax.set_xlabel(r'$\Omega$', labelpad=1.5)
    ax.set_ylabel(r'$F_1(p,\Omega)$', labelpad=1.5)
    ax.legend(loc='upper left', frameon=False, handlelength=2.6, borderaxespad=0.4, labelspacing=0.25)
    fig.savefig(outdir / 'figure1_F1.pdf', metadata={'CreationDate': None})
    plt.close(fig)

    fig = plt.figure(figsize=size)
    ax = fig.add_axes(box)
    for p, colour, style, label in zip(P_VALUES, COLOURS, STYLES, labels):
        ax.plot(Z, curves_g[p], color=colour, ls=style, lw=1.15, label=label, zorder=2)
    ax.axhline(G_BOUND, color=GREY, lw=0.7, zorder=1)
    ax.set_xlim(0, 4)
    top = max(np.max(curves_g[p]) for p in P_VALUES)
    ax.set_ylim(0, 1.08 * top)
    # The legend of the left panel identifies the curves of both panels.
    ax.set_xlabel(r'$\Omega^2$', labelpad=1.5)
    ax.set_ylabel(r'$G(p,\Omega^2)$', labelpad=1.5)
    fig.savefig(outdir / 'figure1_G.pdf', metadata={'CreationDate': None})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('--outdir', type=Path, default=Path('outputs') / 'dcds_figure1',
                        help='directory for the two PDF panels (default: outputs/dcds_figure1)')
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    g, h = taylor_gh(N_TERMS)
    curves_f1 = {p: f1_binary64(float(p), OMEGA, g, h) for p in P_VALUES}
    curves_g = {p: g_binary64(float(p), Z, g, h) for p in P_VALUES}
    run_checks(g, h, curves_f1, curves_g)
    draw(curves_f1, curves_g, args.outdir)
    print('Written:', args.outdir / 'figure1_F1.pdf', args.outdir / 'figure1_G.pdf')


if __name__ == '__main__':
    main()
