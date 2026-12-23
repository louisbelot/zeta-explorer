import math

import matplotlib
import numpy as np
import pytest
from matplotlib.animation import PillowWriter
from PIL import Image

from zeta_explorer.bias import race
from zeta_explorer.bklpr import OddSha
from zeta_explorer.brauer import Slice
from zeta_explorer.bsd import Excision, Group
from zeta_explorer.dedekind import zeros as field_zeros
from zeta_explorer.delta import sato_tate, zeros
from zeta_explorer.funcfield import Fit
from zeta_explorer.li import li_trend
from zeta_explorer.lowlying import OneLevel, w_symplectic
from zeta_explorer.moments import EULER_GAMMA, polynomial_integral
from zeta_explorer.plot import (
    SERIES,
    SURFACE,
    heat_flow_animation,
    phase_colors,
    plot_afe,
    plot_barrier,
    plot_bfkrg,
    plot_bias_densities,
    plot_blfi,
    plot_bmor,
    plot_brauer,
    plot_bsd,
    plot_central_values,
    plot_cm,
    plot_continuation,
    plot_cubic,
    plot_davenport,
    plot_dedekind,
    plot_deep_levels,
    plot_delta,
    plot_domain,
    plot_ec_z,
    plot_effective,
    plot_explicit,
    plot_first_zero,
    plot_florea,
    plot_funcfield,
    plot_gram,
    plot_heat_flow,
    plot_hyperelliptic,
    plot_jensen,
    plot_l_z,
    plot_l_zeros,
    plot_landscape,
    plot_lattices,
    plot_lehmer,
    plot_level,
    plot_li,
    plot_log_z,
    plot_low_lying,
    plot_low_lying_scales,
    plot_maxima,
    plot_mertens,
    plot_moments,
    plot_multieval,
    plot_odd_effective,
    plot_odd_excision,
    plot_onelevel,
    plot_pairs,
    plot_prime_levels,
    plot_race,
    plot_rank_two,
    plot_rs_error,
    plot_search,
    plot_selmer,
    plot_siegel,
    plot_skewes,
    plot_spacing,
    plot_spiral,
    plot_sympower,
    plot_twist_density,
    plot_twist_moments,
    plot_twist_zeros,
    plot_z,
    sweep_sigma,
)
from zeta_explorer.rmt import so_angles
from zeta_explorer.selmer import Law
from zeta_explorer.spacing import first_zeros, zeros_between
from zeta_explorer.values import log_z_sample

matplotlib.use("Agg")


def test_plot_z_marks_every_zero(tmp_path):
    fig = plot_z(10, 30, samples=200)
    zero_markers = fig.axes[0].lines[-1]
    assert len(zero_markers.get_xdata()) == 3
    fig.savefig(tmp_path / "z.png")
    assert (tmp_path / "z.png").stat().st_size > 0


def test_plot_gram_flags_g126_and_g134():
    fig = plot_gram(262, 300, samples=200)
    (bad,) = [line for line in fig.axes[0].lines if line.get_label() == "bad Gram point"]
    assert len(bad.get_xdata()) == 2


def test_plot_rs_error_draws_one_line_per_order():
    fig = plot_rs_error(200, 400, bins=2)
    assert len(fig.axes[0].lines) == 5


def test_phase_colors_hue_and_bands():
    rgb = phase_colors(np.array([1.0, 1j, -1.0, 2.0, 0.0, np.inf]))
    assert rgb.shape == (6, 3)
    assert rgb[0].argmax() == 0
    assert rgb[2].argmax() != 0
    assert np.allclose(rgb[3], rgb[0])
    assert np.isfinite(rgb).all()


def test_plot_domain_image_size():
    fig = plot_domain(0, 10, -1, 2, width=100)
    assert fig.axes[0].images[0].get_array().shape == (30, 100, 3)


def test_plot_spiral_counts_zeros():
    fig = plot_spiral(t_max=26, samples=300)
    assert any("3 times" in text.get_text() for text in fig.axes[0].texts)


def test_plot_continuation_draws_three_series_twice():
    fig = plot_continuation(N=50)
    left, right = fig.axes
    assert len(right.lines) == 3
    assert len(left.lines) == 4


def test_plot_spacing():
    fig = plot_spacing(zeros_between(1000, 1400), bins=20)
    assert len(fig.axes) == 2
    assert "399 zero spacings" in fig.axes[0].get_legend().get_texts()[0].get_text()


def test_plot_explicit_draws_each_truncation():
    fig = plot_explicit(first_zeros(20), counts=(5, 10, 20), x_max=30, samples=100)
    left, right = fig.axes
    labels = [line.get_label() for line in left.lines]
    assert labels[-3:] == ["5 zeros", "10 zeros", "20 zeros"]
    assert len(right.lines) == 4


def test_plot_lehmer_marks_the_pair():
    fig = plot_lehmer(samples=200)
    zoom = fig.axes[1]
    assert "0.0377 apart" in zoom.get_title(loc="left")
    assert len(zoom.lines[-1].get_xdata()) == 2


def test_plot_log_z():
    T = 2 * math.pi * math.exp(8)
    fig = plot_log_z(log_z_sample(T, 2000, np.random.default_rng(1)), T, 8, bins=30)
    texts = [t.get_text() for t in fig.axes[0].get_legend().get_texts()]
    assert texts[0].startswith("log|ζ(1/2 + it)|, 2,000 random t")
    assert "CUE, N = 8" in texts[1]
    assert "arithmetic factor, variance 1.741" in texts[2]
    assert len(fig.axes) == 2


def test_plot_moments_ratios():
    T = np.array([1e4, 1e5])
    rows = np.array([[polynomial_integral(k, t, t + 100) for k in (1, 2, 3)] for t in T])
    fig = plot_moments(T, 100.0, rows)
    for line in fig.axes[0].lines[:3]:
        assert np.allclose(line.get_ydata(), 1)
    assert fig.axes[1].get_yscale() == "log"
    assert fig.axes[1].lines[2].get_ydata()[0] > 10


def test_plot_li_residual():
    n = np.arange(1, 50)
    fig = plot_li(n, li_trend(n) + 1)
    assert np.allclose(fig.axes[1].lines[0].get_ydata(), 1)


def test_plot_landscape_puts_a_pit_at_each_zero():
    fig = plot_landscape(t_max=30, width=120)
    pits = fig.axes[0].collections[-1]
    assert np.allclose(sorted(pits._offsets3d[0]), [14.134725, 21.022040, 25.010858], atol=1e-6)


def test_sweep_sigma_writes_every_frame(tmp_path):
    anim = sweep_sigma(t_max=30, frames=8, samples=300)
    anim.save(tmp_path / "sweep.gif", writer=PillowWriter(fps=6), dpi=40)
    assert Image.open(tmp_path / "sweep.gif").n_frames == 8


def test_plot_multieval_window_beats_direct_sum():
    fig = plot_multieval(heights=(1e4, 1e8), points=2)
    left = fig.axes[0]
    direct, window = (line.get_ydata() for line in left.lines)
    assert np.all(window < 1e-11)
    assert direct[-1] > 1e-9


def test_plot_blfi_slopes_order_the_methods():
    fig = plot_blfi(heights=(1e6, 1e8, 1e10))
    labels = [line.get_label() for line in fig.axes[1].lines]
    slopes = [float(label.rsplit(" ", 1)[1]) for label in labels]
    assert slopes[0] > 0.4
    assert slopes[0] > slopes[1] > slopes[2]

def test_plot_afe_labels_term_counts():
    fig = plot_afe(conductors=(101, 10007), heights=(1, 100), points=2)
    left, right = fig.axes
    assert [t.get_text() for t in left.texts] == ["100 terms", "986 terms"]
    em, smooth = (line.get_ydata() for line in right.lines)
    assert smooth[-1] < em[-1]


def test_plot_l_z_marks_lmfdb_zeros():
    fig = plot_l_z(labels=((4, 3),), t_min=0, t_max=13, samples=200)
    zeros = fig.axes[0].lines[-1].get_xdata()
    assert np.allclose(zeros, [6.020948904697597, 10.243770304166555, 12.988098012312423])


def test_plot_l_zeros_puts_conjugates_side_by_side():
    fig = plot_l_zeros(q=7, T=10)
    labels = [t.get_text() for t in fig.axes[0].get_xticklabels()]
    assert labels == ["2", "4", "3", "5", "6"]


def test_plot_low_lying(tmp_path):
    a = OneLevel([np.array([0.6, 1.4]), np.array([0.9])])
    b = OneLevel([np.array([0.1, 1.2]), np.array([0.4, 2.2])])
    fig = plot_low_lying(a, b, ("quadratic", "mod p"), bins=6)
    fig.savefig(tmp_path / "low.png")
    assert len(fig.axes) == 2


def test_plot_low_lying_scales_fits_through_origin():
    fams = {1e3: OneLevel([np.array([0.1, 0.5])] * 4), 1e5: OneLevel([np.array([0.2, 0.9])] * 4)}
    fig = plot_low_lying_scales(fams, window=(0.0, 0.3), bins=6)
    excess = 1 / 0.3 - np.mean(w_symplectic(np.linspace(0, 0.3, 2001)))
    u = 1 / np.log([1e3, 1e5])
    slope = excess * u.sum() / np.square(u).sum()
    assert fig.axes[1].get_legend().get_texts()[0].get_text() == f"{slope:.2f} / log |d|"
    assert len(fig.axes[0].lines) == 3


def test_plot_low_lying_scales_draws_ratios():
    fams = {4e3: OneLevel([np.array([0.2, 1.5])] * 4), 1e5: OneLevel([np.array([0.25, 1.6])] * 4)}
    ds = {4e3: np.array([-4003, 4001]), 1e5: np.array([-100003, 100001])}
    fig = plot_low_lying_scales(fams, bins=6, ratios=ds)
    labels = [t.get_text() for t in fig.axes[1].get_legend().get_texts()]
    assert labels[1:] == ["ratios conjecture, d = ±D", "ratios conjecture, same characters"]
    assert len(fig.axes[0].lines) == 6


def test_plot_first_zero(tmp_path):
    fams = {4e3: OneLevel([np.array([0.5]), np.array([0.7, 1.2]), np.array([0.3])])}
    fig = plot_first_zero(fams, n_grid=[1.5, 2.0, 3.0])
    fig.savefig(tmp_path / "first.png")
    assert "N = " in fig.axes[1].get_legend().get_texts()[0].get_text()


def test_plot_ec_z(tmp_path):
    fig = plot_ec_z(t_max=3.0, samples=61)
    fig.savefig(tmp_path / "ec.png")
    titles = [ax.get_title(loc="left") for ax in fig.axes]
    assert [t.split(":")[0] for t in titles] == ["11a3", "37a1", "389a1", "5077a1"]
    assert [t.split("order ")[1][0] for t in titles] == ["0", "1", "2", "3"]


def test_plot_central_values(tmp_path):
    fig = plot_central_values([5, 12, 232], [2.838, 1.832, 0.0], 6.346046521, c_max=3)
    fig.savefig(tmp_path / "central.png")
    labels = [t.get_text() for t in fig.axes[0].get_legend().get_texts()]
    assert labels == ["L(E_d, 1/2) ≠ 0 (2)", "L(E_d, 1/2) = 0, rank 2 (1)"]


def test_plot_twist_zeros(tmp_path):
    rng = np.random.default_rng(0)
    fig = plot_twist_zeros(rng.uniform(0.1, 1.0, 50), rng.uniform(0.3, 1.4, 50),
                           rng.uniform(0.1, 1.0, 200), 8, 0.0389, n_grid=[1.5, 2.0, 3.0])
    fig.savefig(tmp_path / "twists.png")
    labels = [t.get_text() for t in fig.axes[0].get_legend().get_texts()]
    assert labels[-1] == "SO(16) with Λ(1) ≥ 0.0389"


def test_plot_odd_excision_finds_the_repulsive_cut(tmp_path):
    theta = so_angles(3, 20_000, seed=1, odd=True)
    lam = np.prod(2 - 2 * np.cos(theta), axis=1) * np.exp(1.5)
    x = 3 * theta[lam >= 20, 0][:800] / np.pi
    fig = plot_odd_excision(x, theta, {"densities": 0.3, "probabilities": 2.0}, c_max=200)
    fig.savefig(tmp_path / "odd.png")
    best = fig.axes[1].get_legend().get_texts()[-1].get_text()
    assert 10 <= float(best.split("= ")[1]) <= 40


def test_plot_heat_flow_squares_the_gap(tmp_path):
    ts = np.array([0.1, 0.0, -0.1])
    paths = [np.array([1.0, 2.0, 4.0 + 0j]), np.array([1.5, 2.5, 4.0 + 0j]),
             np.array([4.0 + 0j, 2.0 + 0.5j])]
    fig = plot_heat_flow(ts, paths, -0.05, 2.0)
    fig.savefig(tmp_path / "heat.png")
    assert list(fig.axes[1].lines[0].get_ydata()) == pytest.approx([1.0, 1.0, -1.0])


def test_heat_flow_animation_writes_every_frame(tmp_path):
    ts = np.array([0.05, 0.0])
    paths = [np.array([28.2 + 0j, 42.1 + 0j]), np.array([28.27 + 0j, 42.05 + 0j])]
    anim = heat_flow_animation(ts, paths, 20.0, 45.0, samples=100)
    anim.save(tmp_path / "heat.gif", writer=PillowWriter(fps=5))
    assert Image.open(tmp_path / "heat.gif").n_frames == 2


def test_plot_race_marks_first_lead(tmp_path):
    fig = plot_race(T=200.0, x_max=30_000, samples=300)
    fig.savefig(tmp_path / "race.png")
    texts = [t.get_text() for t in fig.axes[1].texts]
    assert texts == ["26861"]


def test_plot_bias_densities(tmp_path):
    fig = plot_bias_densities([race(3, 2, 1, 50.0), race(4, 3, 1, 50.0)])
    fig.savefig(tmp_path / "bias.png")
    labels = [t.get_text() for t in fig.axes[0].get_legend().get_texts()]
    assert [x.split(":")[0] for x in labels] == ["q = 3, 2 vs 1", "q = 4, 3 vs 1"]


def test_plot_jensen_ratio_panel():
    ns = np.array([1.0, 10.0, 100.0])
    roots = np.tile([-1.0, 1.0], (3, 1))
    delta = np.array([0.4, 0.2, 0.1])
    fig = plot_jensen(ns, roots, {2: 3 * delta}, delta, 2)
    assert np.allclose(fig.axes[1].lines[0].get_ydata(), 3)
    assert len(fig.axes[0].lines) == 4


def test_plot_maxima_limits():
    rng = np.random.default_rng(0)
    zeta = {21.3: rng.gumbel(size=500) / 2 + 0.3}
    cue = {21: rng.gumbel(size=500) / 2, 50: rng.gumbel(size=500) / 2}
    shift = np.full(500, 0.2)
    shift[::2] = -0.2
    fig = plot_maxima(zeta, cue, shift)
    assert fig.axes[1].lines[-1].get_ydata()[0] == EULER_GAMMA
    assert fig.axes[2].lines[2].get_ydata()[0] == pytest.approx(np.pi / np.sqrt(12))
    added = fig.axes[2].lines[3].get_ydata() ** 2 - fig.axes[2].lines[1].get_ydata() ** 2
    assert np.allclose(added, 0.04)


def test_plot_davenport_counts():
    off = np.array([0.8 + 85.7j, 0.2 + 85.7j, 0.6 + 300j, 0.4 + 300j])
    line = np.linspace(5, 400, 300)
    fig = plot_davenport(off, line, 1.4, 400.0)
    assert fig.axes[1].get_title(loc="left") == "4 zeros off the line, 300 on it"
    share = fig.axes[2].lines[0].get_ydata()
    assert np.all((share > 0) & (share < 0.05))
    assert "0.8000" in fig.axes[0].texts[0].get_text()


def test_plot_delta_panels():
    st = sato_tate(1 << 12)
    fig = plot_delta(st, zeros(20), np.geomspace(100, 4000, 50))
    assert fig.axes[0].get_title(loc="left").endswith("9.222379")
    assert fig.axes[1].get_title(loc="left").startswith(f"{len(st.p):,} primes")
    labels = [t.get_text() for t in fig.axes[2].get_legend().get_texts()]
    assert labels == ["Sym^1, ε = +1", "Sym^2, ε = +1", "Sym^3, ε = -1"]


def test_plot_dedekind_counts():
    gz, gl = field_zeros(-4, 120.0, per_gap=16)
    fig = plot_dedekind(-4, gz, gl)
    n = len(gz) + len(gl) - 1
    assert fig.axes[1].get_title(loc="left").startswith(f"{n:,} spacings")
    zero_marks = [ln for ln in fig.axes[0].lines if ln.get_marker() == "o"]
    assert sum(len(ln.get_xdata()) for ln in zero_marks) == int(
        np.sum((gz > 100) & (gz < 112)) + np.sum((gl > 100) & (gl < 112)))


def test_plot_mertens_panels():
    x = np.geomspace(10, 1e4, 50)
    t = np.linspace(-1, 1, 21)
    fig = plot_mertens(x, np.zeros_like(x), np.zeros_like(x), t, [("y+", t), ("y-", -t)],
                       [10, 20], [0.5, 0.7], [-0.4, -0.6], 79)
    assert len(fig.axes) == 3
    assert fig.axes[0].get_xscale() == "log"
    assert fig.axes[0].get_legend().get_texts()[1].get_text() == "explicit formula, 79 zeros"
    assert list(fig.axes[2].lines[1].get_ydata()) == [0.4, 0.6]


def test_plot_skewes_shades_the_proof():
    w = np.linspace(0, 1, 101)
    fig = plot_skewes(w * 10, np.sin(w), [5.0], w, w, 0.5, 0.75, 1000)
    assert fig.axes[0].texts[0].get_text() == "5.000"
    assert len(fig.axes[1].collections) == 1


def test_plot_effective_panels():
    x = np.geomspace(200, 1e6, 5)
    err = {"A + B": x**-0.5, "A + B − C": x**-1.0}
    rms = {0.0: ([1e4, 1e6], [0.28, 0.27]), 0.2: ([1e4, 1e6], [0.2, 0.16])}
    model = {0.2: ([1e4, 1e6], [0.21, 0.16])}
    rng = np.random.default_rng(1)
    hist = {0.0: (rng.uniform(-0.5, 0.5, 500), None), 0.2: (rng.normal(0, 0.1, 500),) * 2}
    fig = plot_effective(x, err, err, 0.2, 0.2, rms, model, hist, 1e8)
    assert fig.axes[0].get_yscale() == "log"
    assert len(fig.axes[0].lines) == 4
    assert fig.axes[2].get_title(loc="left") == "Displacements near x = 10⁸"
    assert [t.get_text() for t in fig.axes[1].get_legend().get_texts()] == [
        "t = 0", "t = 0.2", "random phase model"]


def test_plot_twist_density_scores_both_curves(tmp_path):
    rng = np.random.default_rng(2)
    x = np.linspace(0, 3, 301)
    fams = {"even": (1, rng.uniform(0, 3, 900), 300, np.ones_like(x)),
            "odd": (-1, rng.uniform(0, 3, 900), 300, np.ones_like(x))}
    fig = plot_twist_density(x, fams)
    fig.savefig(tmp_path / "density.png")
    labels = [t.get_text() for t in fig.axes[1].get_legend().get_texts()]
    assert labels[1].startswith("SO(odd)")
    assert float(labels[0].split("= ")[1]) < float(labels[1].split("= ")[1])


def test_plot_odd_effective(tmp_path):
    thetas = {n: so_angles(n, 4000, seed=n, odd=True) for n in (2, 3)}
    first = 3.5 * thetas[3][:400, 0] / np.pi
    fig = plot_odd_effective(first, np.full(400, 3.0), thetas, 0.01)
    fig.savefig(tmp_path / "effective.png")
    labels = [t.get_text() for t in fig.axes[1].get_legend().get_texts()]
    assert labels[-1] == "Gross-Zagier floor: drops 1.00%"
    assert float(labels[1].split("= ")[1]) < float(labels[0].split("= ")[1])


def test_plot_sympower_panels():
    t = np.linspace(0, 10, 60)
    g = np.array([2.0, 4.5, 7.0])
    curves = {"sym² Δ": (t, np.sin(t), g), "sym³ Δ": (t, np.cos(t), g)}
    fig = plot_sympower(curves, t, t / 3, g, (6.0, 10.0), "sym² of 11a")
    assert [ax.get_ylabel() for ax in fig.axes[:2]] == ["sym² Δ", "sym³ Δ"]
    assert fig.axes[2].get_title(loc="left") == "S(t) for sym² of 11a"
    assert len(fig.axes[2].get_lines()) == 3


def test_plot_rank_two(tmp_path):
    rng = np.random.default_rng(0)
    fig = plot_rank_two(rng.uniform(0.3, 1.5, 40), rng.lognormal(0, 1, 40), 4,
                        rng.uniform(0.3, 1.5, 300), rng.lognormal(0, 1, 300))
    fig.savefig(tmp_path / "rank2.png")
    labels = [t.get_text() for t in fig.axes[0].get_legend().get_texts()]
    assert labels[0] == "rank 2 twists (40)"
    assert labels[4] == "interaction: pair at 1, N = 4"
    fig = plot_rank_two(rng.uniform(0.3, 1.5, 40), rng.lognormal(0, 1, 40), 4,
                        rng.uniform(0.3, 1.5, 300), rng.lognormal(0, 1, 300),
                        excised=rng.uniform(0.5, 1.5, 300), removed=0.25)
    labels = [t.get_text() for t in fig.axes[0].get_legend().get_texts()]
    assert "interaction, smallest 25% of Λ''(1) removed" in labels


def test_plot_barrier_panels(tmp_path):
    th = np.linspace(0, 2 * np.pi, 50, endpoint=False)
    images = {0.0: 3 + np.exp(1j * th), 0.2: 2 + 0.5 * np.exp(1j * th)}
    edges = [(1e4, 2e4, {"Lemma 8.5, N tracked": 0.03, "Lemma 8.5, coefficients at N+": 0.02,
                         "triangle inequality": -0.1})]
    fig = plot_barrier(images, [0.0, 0.1], [0.1, 0.1], [400, 50], edges, 2e-3, 6e10)
    fig.savefig(tmp_path / "barrier.png")
    assert len(fig.axes[0].lines) == 3
    assert fig.axes[1].get_title(loc="left") == "2 time steps, winding number 0 at each"
    assert fig.axes[2].get_xscale() == "log"


def test_plot_bsd_panels(tmp_path):
    rng = np.random.default_rng(0)
    groups = tuple(Group(a, n, 0.1 * (a + 1), 0.15 * (a + 1), rng.random(m), rng.random(500))
                   for a, n, m in [(0, 300, 280), (1, 200, 150), (2, 40, 30)])
    scan = [Excision(q, 8, 430, 0.9, 0.12, 0.2, 0.25, 0.2, 0.06, 0.05, 0.04, groups)
            for q in (5, 7)]
    fig = plot_bsd(scan[0], scan)
    fig.savefig(tmp_path / "bsd.png")
    assert [p.get_height() for p in fig.axes[0].patches] == pytest.approx([0.1, 0.2, 0.3])
    assert len(fig.axes[1].get_legend().get_texts()) == 3
    assert len(fig.axes[2].patches) == 8


def test_plot_funcfield_panels(tmp_path):
    rng = np.random.default_rng(0)
    scan = [Fit(q, 4, 100, 120, 0.1, 0.2, 0.2, 0.1, 0.05) for q in (11, 13, 17)]
    fig = plot_funcfield(rng.random(50), rng.random(500), rng.random(400),
                         [0, 1, 2, 2, 4], scan, 7, 8)
    fig.savefig(tmp_path / "funcfield.png")
    assert [p.get_height() for p in fig.axes[1].patches] == [1, 1, 2, 1]
    assert len(fig.axes[2].lines) == 3
    assert fig.axes[0].get_legend().get_texts()[2].get_text() == "50 rank 0 twists"


def test_plot_selmer_panels(tmp_path):
    h = np.array([0.4, 0.3, 0.2, 0.1, 0, 0, 0, 0])
    laws = [Law(q, 3, 100, h, h.copy(), 1.9, 2.0) for q in (11, 13, 17)]
    rng = np.random.default_rng(0)
    draws = [rng.integers(0, 4, 200) for _ in range(4)]
    b = np.array([0.64, 0.24, 0.12])
    odd = [OddSha(q, 5, p, 100, np.array([0.8, 0.2, 0]), b, b) for q in (11, 13) for p in (3, 5)]
    fig = plot_selmer(laws, [2, 4, 6, 8], draws, odd)
    fig.savefig(tmp_path / "selmer.png")
    assert len(fig.axes[0].lines) == 7
    assert fig.axes[0].lines[0].get_ydata()[0] == pytest.approx(0.4 / 0.6)
    assert len(fig.axes[1].lines) == 6
    assert fig.axes[2].get_title(loc="left") == "Odd part of Sha, N = 5"


def test_plot_twist_moments_panels(tmp_path):
    gaps = {3: ([2, 4, 6], [0.4, 0.13, 0.05]), 5: ([2, 4], [0.3, 0.07])}
    ratios = np.array([[0.9, 0.6], [0.95, 0.8], [0.99, 0.9]])
    fig = plot_twist_moments(gaps, [11, 13, 17], ratios, [1, 2], 4)
    fig.savefig(tmp_path / "moments.png")
    assert len(fig.axes[0].lines) == 5
    assert fig.axes[0].lines[1].get_ydata()[2] == pytest.approx(0.4 / 9)
    assert fig.axes[1].lines[1].get_ydata().tolist() == [0.6, 0.8, 0.9]


def test_plot_hyperelliptic_panels(tmp_path):
    gaps = {3: ([2, 3, 4], [-8e-3, 4e-3, -7e-4]), 5: ([2, 3], [-3e-4, 3e-4])}
    ratios = {1: ([3, 5], [2], np.array([[0.95], [0.98]])),
              2: ([3, 5, 7], [1, 2], np.array([[0.9, 0.8], [0.95, 0.85], [0.96, 0.9]]))}
    rng = np.random.default_rng(0)
    fig = plot_hyperelliptic(gaps, ratios, rng.uniform(0, 2, 500), rng.uniform(0, 2, 500), "data")
    fig.savefig(tmp_path / "hyperelliptic.png")
    assert len(fig.axes[0].lines) == 8
    assert fig.axes[0].lines[1].get_markerfacecolor() == SURFACE
    assert fig.axes[0].lines[2].get_markerfacecolor() == SERIES
    labels = [t.get_text() for t in fig.axes[1].get_legend().get_texts()]
    assert labels == ["g = 1, k = 2", "g = 2, k = 1", "g = 2, k = 2"]


def test_plot_florea_panels(tmp_path):
    first = {5: ([2, 3, 4, 5], [-0.06, 0.4, -0.3, 0.1], [0.007, 0.013, 0.019, 0.026])}
    gaps = {(3, 2): ([3, 4, 5], [1.5e-3, -4e-4, 3e-5]), (3, 3): ([3, 4], [1e-3, -7e-4])}
    leading = {2: ([50, 200], [1.05, 1.01])}
    fig = plot_florea(first, gaps, leading)
    fig.savefig(tmp_path / "florea.png")
    assert [line.get_marker() for line in fig.axes[0].lines[1:5]] == ["^", "o", "s", "^"]
    assert fig.axes[1].lines[2].get_markerfacecolor() == SURFACE
    assert fig.axes[2].lines[0].get_ydata().tolist() == [1.05, 1.01]


def test_plot_onelevel_panels(tmp_path):
    traces = {1: ([0.0, 0.28, 0.0, 0.9], [0, 1, 0, 1]), -1: ([0.0, 0.27, 0.0, 0.65], [1, 1, 1, 2])}
    gaps = {2: ([2, 4, 6], [0.4, 2e-3, 4e-3])}
    fig = plot_onelevel(traces, [0.0, 0.278, 0.0, 0.742], gaps,
                        ([2, 4], [0.0, -0.36], [0.0, -0.361], -1.15))
    fig.savefig(tmp_path / "onelevel.png")
    assert fig.axes[0].lines[4].get_xdata().tolist() == [2, 4]
    assert fig.axes[1].lines[0].get_ydata().tolist() == [0.4, 2e-3, 4e-3]
    assert list(fig.axes[2].lines[2].get_ydata()) == [-1.15, -1.15]


def test_plot_cubic_panels(tmp_path):
    means = {"cubic twists": [0.0, -0.01, 0.05, 0.0], "E ⊗ χ": [0.0, 0.03, 0.0, 0.2]}
    rng = np.random.default_rng(0)
    gaps = {4: ([3, 6, 9], [1e-1, 1e-2, 1e-3]), 5: ([3, 6, 9], [2e-1, 3e-2, 2e-3])}
    fig = plot_cubic(means, rng.uniform(0, np.pi, 500), rng.uniform(0, np.pi, 500), 10, gaps, 7)
    fig.savefig(tmp_path / "cubic.png")
    assert fig.axes[0].lines[0].get_ydata().tolist() == [0, 1, 0, 1]
    assert fig.axes[0].lines[2].get_ydata().tolist() == [0.0, 0.03, 0.0, 0.2]
    assert fig.axes[2].lines[1].get_ydata().tolist() == [2e-1, 3e-2, 2e-3]


def test_plot_cm_panels(tmp_path):
    means = {3: [0.0, 0.0, 0.01], 4: [0.5, -0.04, -0.06]}
    rng = np.random.default_rng(0)
    angles = {"sextic": rng.uniform(-np.pi, np.pi, 500), "quartic": rng.uniform(-np.pi, np.pi, 300)}
    gaps = {2: [0.5, 0.1, 0.0], 3: [0.0, 0.02, 0.01], 4: [1e-3, 0.0, 0.0]}
    fig = plot_cm(means, means, angles, gaps, 7)
    fig.savefig(tmp_path / "cm.png")
    assert fig.axes[0].lines[1].get_ydata().tolist() == [0.0, 0.0, 0.01]
    assert fig.axes[2].lines[0].get_ydata().tolist() == [0.5, 0.02, 1e-3]


def test_plot_siegel_panels(tmp_path):
    needed = {"pass 1": np.array([80, 900, 5000]), "pass 2": np.array([2e5, 4e6])}
    n = np.array([1, 10, 100])
    curves = {"a": (n, np.array([0.5, 3.0, 9.0]), 8.0), "b": (n, np.array([0.4, 1.0, 2.0]), 9.5)}
    fig = plot_siegel(needed, curves)
    fig.savefig(tmp_path / "siegel.png")
    assert fig.axes[1].lines[0].get_ydata().tolist() == [0.5, 3.0, 9.0]
    assert list(fig.axes[1].lines[1].get_ydata()) == [8.0, 8.0]
    assert len(fig.axes[0].patches) == 2 * 59


def test_plot_bmor_panels(tmp_path):
    ell = np.array([2.0, 3.0, 4.0])
    dev = np.array([0.5, -1.0, 0.25])
    T = np.array([1.0, 2.0, 3.0])
    fig = plot_bmor(ell, dev, T, dev, ell, "chi")
    fig.savefig(tmp_path / "bmor.png")
    assert fig.axes[0].collections[0].get_offsets()[:, 1].tolist() == [0.5, 1.0, 0.25]
    assert fig.axes[1].lines[0].get_ydata().tolist() == [0.5, -1.0, 0.25]


def test_plot_bfkrg_panels(tmp_path):
    exact = {"first": [0.5, 0.7], "second": [0.8, 2.0], "derivative": [1.0, 6.0]}
    predicted = {"first": [0.6, 0.66], "second": [1.5, 2.1], "derivative": [3.0, 6.5]}
    fig = plot_bfkrg([0, 1], exact, predicted, 0.3, 5)
    fig.savefig(tmp_path / "bfkrg.png")
    assert fig.axes[0].lines[2].get_ydata().tolist() == [0.8, 2.0]
    assert fig.axes[1].lines[2].get_ydata() == pytest.approx([2.0, 0.5])


def test_plot_brauer_panels(tmp_path):
    def sl(n, bs):
        bs = np.array(bs)
        return Slice(3, n, n, bs, 3.0 ** (n * bs), np.zeros(len(bs)), bs, bs)

    fig = plot_brauer([sl(1, [0.0, 0.5]), sl(2, [0.2, 0.6, 1.0])], [(3, 1, 0.5), (3, 2, 4.0)])
    fig.savefig(tmp_path / "brauer.png")
    assert fig.axes[0].lines[0].get_ydata().tolist() == pytest.approx([0.25, 0.6])
    assert fig.axes[0].lines[1].get_ydata().tolist() == [0.0, 0.2]
    assert fig.axes[2].lines[0].get_ydata() == pytest.approx(np.log([0.5, 4.0]))


def test_plot_lattices_panels(tmp_path):
    sols = [(7, 2, 2, 3.0, complex(0.5, 1.2)), (7, 2, 3, 0.75, None),
            (3, 3, 2, 4.0, complex(0.0, 1.5))]
    fig = plot_lattices(sols)
    fig.savefig(tmp_path / "lattices.png")
    shapes = [ln for ln in fig.axes[0].lines if ln.get_marker() == "o"]
    assert len(fig.axes[0].lines) == 5
    assert [ln.get_xdata().tolist() for ln in shapes] == [[0.0], [0.5]]
    assert fig.axes[1].lines[0].get_ydata() == pytest.approx([np.log(4.0)])
    assert len(fig.axes[1].lines) == 3


def test_plot_search_panels(tmp_path):
    fig = plot_search([(0, 10, 4), (1, 90, 12)], [(0, 0.01), (1, 0.1)], [(0, 0.02), (1, 0.05)])
    fig.savefig(tmp_path / "search.png")
    assert fig.axes[0].lines[1].get_ydata().tolist() == [4, 12]
    assert fig.axes[1].lines[0].get_ydata().tolist() == [0.01, 0.1]
    assert fig.axes[0].get_yscale() == "log"


def test_plot_pairs(tmp_path):
    h, n = 0.1, 30
    x1 = (np.arange(n) + 0.5) * h
    x2 = (np.arange(n) + 1.0) * h
    S = np.sinc
    w2 = ((1 - S(2 * x1))[:, None] * (1 - S(2 * x2))[None, :]
          - (S(x1[:, None] - x2[None, :]) - S(x1[:, None] + x2[None, :])) ** 2)
    rng = np.random.default_rng(1)
    pairs = rng.uniform(0, 3, (200, 2))
    first = rng.uniform(0.2, 1.5, 100)
    band = np.linspace(0, 1, n)
    fig = plot_pairs(h, w2, w2, pairs, 50, first, {"a": (band, band + 0.1), "b": (band, band)},
                     band)
    fig.savefig(tmp_path / "pairs.png")
    labels = [t.get_text() for t in fig.axes[1].get_legend().get_texts()]
    assert labels[-1] == f"data, {int(((pairs[:, 0] >= 0.8) & (pairs[:, 0] < 1.2)).sum())} pairs"


def test_plot_level(tmp_path):
    from zeta_explorer import atkin, zubrilina

    edges = np.linspace(0, 2.5, 11)
    y = np.linspace(0.005, 2.5, 200)
    mid = (edges[1:] + edges[:-1]) / 2
    two = (zubrilina.density(2, mid), 0.8 * zubrilina.density(2, mid), zubrilina.density(2, y))
    six = (atkin.density(6, mid), atkin.density(6, y), zubrilina.density(6, mid),
           zubrilina.density(6, y))
    fig = plot_level(edges, y, two, six, ("weight 2", "weight 6"))
    fig.savefig(tmp_path / "level.png")
    assert len(fig.axes) == 2
    assert len(fig.axes[1].get_legend().get_texts()) == 4


def test_plot_prime_levels(tmp_path):
    from zeta_explorer import zubrilina

    edges = np.linspace(0, 2.5, 11)
    y = np.linspace(0.005, 2.5, 200)
    mid = (edges[1:] + edges[:-1]) / 2
    panels = [(zubrilina.density(k, mid, prime=True), zubrilina.density(k, y, prime=True),
               zubrilina.density(k, y)) for k in (2, 4)]
    fig = plot_prime_levels(edges, y, panels, ["weight 2", "weight 4"])
    fig.savefig(tmp_path / "prime_level.png")
    assert len(fig.axes) == 2
    assert fig.axes[0].get_legend().get_texts()[1].get_text() == "prime-level density"
    assert fig.axes[1].get_legend() is None


def test_plot_bogomolny(tmp_path):
    from zeta_explorer.plot import plot_bogomolny

    u = np.linspace(0.05, 2.95, 30)
    s = np.linspace(0.04, 2.96, 38)
    ells = np.array([0.5, 1.0, 4.0, 16.0])
    panel = {
        "title": "test", "short": "n = 1", "zeros": 1000, "u": u, "residual": 0 * u,
        "err": 0 * u + 1e-3, "x": u, "bk": 0 * u, "s": s, "gap_residual": 0 * s,
        "gap_err": 0 * s + 1e-3, "sg": s, "cue": 0 * s, "n_eff": 5.6, "s2": 0.1 * ells,
        "s2_err": 0 * ells, "s2_pred": 0.1 * ells,
    }
    fig = plot_bogomolny([panel, panel], ells, 0.2 * ells)
    fig.savefig(tmp_path / "bogomolny.png")
    assert len(fig.axes) == 4
    assert fig.axes[3].get_xscale() == "log"
    labels = [t.get_text() for t in fig.axes[2].get_legend().get_texts()]
    assert "CUE to order 1/N², N_eff = 5.60" in labels


def test_plot_kernel_spacing(tmp_path):
    from zeta_explorer.plot import plot_kernel_spacing

    s = np.linspace(0.04, 2.96, 38)
    panel = {
        "title": "test", "zeros": 1000, "s": s, "residual": 0 * s, "err": 0 * s + 1e-2,
        "sg": s, "bblm": 0 * s, "bfm": 0 * s, "beta": 1.1, "n_eff": 5.6,
    }
    chi2 = {
        "n_eff": [2.8, 5.6], "labels": ["10⁶", "10¹²"],
        "series": {"GUE": [60, 26], "CUE": [170, 16], "kernel": [11, 1.8]},
    }
    L = np.linspace(10, 40, 20)
    shrink = {
        "L": L, "leading": 3 / L**2, "bk": 3.1 / L**2, "L_data": [12.0, 26.0],
        "data": [0.02, 0.005], "err": [1e-3, 1e-3],
    }
    fig = plot_kernel_spacing([panel, panel], chi2, shrink)
    fig.savefig(tmp_path / "kernel.png")
    assert len(fig.axes) == 4
    assert fig.axes[2].get_yscale() == "log"


def test_plot_deep_levels(tmp_path):
    from zeta_explorer import zubrilina

    edges = np.linspace(0, 2.5, 11)
    y = np.linspace(0.005, 2.5, 200)
    mid = (edges[1:] + edges[:-1]) / 2
    rms = {"squarefree": ([1200, 2200, 4200], [0.05, 0.03, 0.02]), "prime": ([2300], [0.06])}
    fig = plot_deep_levels(edges, y, zubrilina.density(2, mid), zubrilina.density(2, y),
                           "weight 2", rms)
    fig.savefig(tmp_path / "deep.png")
    assert fig.axes[1].get_xscale() == "log"
    assert [t.get_text() for t in fig.axes[1].get_legend().get_texts()] == ["squarefree", "prime"]


def test_plot_ecertified(tmp_path):
    from zeta_explorer.plot import plot_ecertified

    t = np.linspace(0.01, 16.5, 400)
    fam = {"odd": (np.array([1e3, 1e5]), np.array([0.6, 0.8])),
           "even": (np.array([2e4]), np.array([0.7]))}
    fig = plot_ecertified(t, np.sin(3 * t), [(1.0, 1.1), (2.0, 2.1)], 6.5, 16.5, -7, fam)
    fig.savefig(tmp_path / "ecertified.png")
    left, right = ([x.get_text() for x in ax.get_legend().get_texts()] for ax in fig.axes)
    assert right == ["odd (2)", "even (1)"]
    assert "2 certified sign changes" in left


def test_plot_sha(tmp_path):
    from zeta_explorer.plot import plot_sha
    from zeta_explorer.sha import Comparison, Profile

    prof = {False: Profile(np.array([2.0, 8.0]), np.array([-0.1, 0.1]), np.array([0.02, 0.03]),
                           np.array([50, 40])),
            True: Profile(np.array([8.0, 30.0]), np.array([0.1, 0.2]), np.array([0.03, 0.05]),
                          np.array([60, 30]))}
    c = Comparison(0.05, 0.01, 0.0002, 4, 100, 80)
    fig = plot_sha(prof, {"x1": (c, c), "x2 - x1": (c, c)})
    fig.savefig(tmp_path / "sha.png")
    assert fig.axes[0].get_xscale() == "log"
    ticks = [t.get_text() for t in fig.axes[1].get_yticklabels()]
    assert ticks[1] == "x1, same |d| and L(E_d, 1)"
    assert " p < 0.001" in [x.get_text() for x in fig.axes[1].texts]


def test_plot_conditional(tmp_path):
    from zeta_explorer.conditional import Binned
    from zeta_explorer.plot import plot_conditional

    u = np.array([0.1, 0.5, 0.9])
    b = Binned(u, np.array([0.1, 0.3, 0.6]), np.full(3, 0.01), np.array([0.1, 0.35, 0.8]),
               np.array([50, 50, 50]))
    cells = Binned(np.array([3.0, 30.0, 300.0]), np.array([-0.2, 0.0, 0.2]), np.full(3, 0.02),
                   np.array([-0.2, 0.0, 0.25]), np.array([40, 40, 40]))
    fig = plot_conditional({"raw": b, "local": b}, cells, 0.37)
    fig.savefig(tmp_path / "conditional.png")
    assert fig.axes[1].get_xscale() == "log"
    labels = [x.get_text() for x in fig.axes[0].get_legend().get_texts()]
    assert labels[2:] == ["raw", "local"]


def test_plot_segmented(tmp_path):
    from zeta_explorer.plot import plot_segmented

    rng = np.random.default_rng(0)
    tables = [{"label": f"10^{e}", "diff": rng.uniform(0, 1e-8, 500), "max": 1e-8}
              for e in (21, 22)]
    cost = {"terms": [1e8, 1e9, 1e10], "seconds": [2, 20, 200], "labels": ["a", "b", "c"],
            "workers": 15}
    u = np.linspace(0.01, 2.99, 150)
    pair = [{"label": "10^20", "zeros": 1000, "mid": u, "residual": 0 * u, "err": 0 * u + 1e-3,
             "grid": u, "bk": 0 * u}]
    s = np.linspace(0.04, 2.96, 38)
    spacing = {"title": "test", "zeros": 1000, "s": s, "residual": 0 * s, "err": 0 * s + 1e-2,
               "sg": s, "bblm": 0 * s, "bfm": 0 * s, "beta": 1.1, "n_eff": 8.5}
    fig = plot_segmented(tables, cost, pair, spacing)
    fig.savefig(tmp_path / "segmented.png")
    assert len(fig.axes) == 4
    assert fig.axes[1].get_xscale() == "log"
