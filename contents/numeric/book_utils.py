"""Plotly figures and tables of the numerical part of the book.

The data are produced by ``code/run_advection_1d.sh`` and ``code/run_burgers_1d.sh`` (see the page "Programs and data").
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import plotly.graph_objects as go
import plotly.io as pio
from IPython.display import HTML, display
from plotly.subplots import make_subplots

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code"))
import mrpost as mp  # noqa: E402
try:
    import mrpost2d as m2  # noqa: E402  (2D Burgers case, not distributed for the moment)
except ImportError:
    m2 = None

DATA = ROOT / "data"
LEVELS = [7, 8, 9, 10, 11, 12]
MIN_LEVEL = 3

pio.templates.default = "seaborn"

# Same hues as the figures of the paper; series are also told apart by marker shape.
C_UNIF, C_S0, C_S1 = "rgb(76,114,176)", "rgb(221,132,82)", "rgb(85,168,104)"
C_REF, C_SOL = "rgb(76,114,176)", "rgb(221,132,82)"
C_ERR_REF, C_ERR_UNIF = "rgb(196,78,82)", "rgb(129,114,179)"

CASE_TITLES = {
    "advection_1d": "1D linear advection",
    "burgers_1d": "1D inviscid Burgers",
}
SCHEMES = {1: "upwind", 2: "Lax-Wendroff", 3: "OS-3"}


def eps_tag(eps: str | float) -> str:
    eps = float(eps)
    return f"{eps:.0e}".replace("e-0", "e-").replace("e+0", "e+")


def _dirs(case, order, eps):
    base = DATA / case / f"order{order:02d}"
    return base, base / "uniform", base / f"eps{eps_tag(eps)}"


def _ref(base):
    return np.load(base / "reference.npz")


# --------------------------------------------------------------------------- errors
def compute_errors(case: str, order: int, eps: str | float):
    """L1 errors (normalised as in the paper) at the final time for every max level."""
    base, unif, mr = _dirs(case, order, eps)
    ref = _ref(base)
    rows = []
    for L in LEVELS:
        u = ref[f"final_L{L}"]
        v = mp.reconstruct(mp.read_leaves(unif / f"L{L}.h5.gz"))
        row = {"level": L, "err_unif": mp.l1_error(v, u)}
        for sh in (0, 1):
            lw = mp.read_leaves(mr / f"shat{sh}" / f"L{L}.h5.gz")
            w = mp.reconstruct(lw)
            row[f"err_s{sh}"] = mp.l1_error(w, u)
            row[f"diff_s{sh}"] = mp.l1_error(w, v)
            row[f"compr_s{sh}"] = lw.compression
        rows.append(row)
    return rows, int(ref["ref_level"])


def plot_convergence(case: str, order: int, eps: str | float, show_table: bool = True):
    rows, ref_level = compute_errors(case, order, eps)
    L = np.array([r["level"] for r in rows])
    eu = np.array([r["err_unif"] for r in rows])
    e0 = np.array([r["err_s0"] for r in rows])
    e1 = np.array([r["err_s1"] for r in rows])
    c0 = [f"{r['compr_s0']:.2f}" for r in rows]
    c1 = [f"{r['compr_s1']:.2f}" for r in rows]

    fig = go.Figure()
    fig.add_trace(go.Scatter(x=L, y=eu, mode="markers", marker=dict(symbol="circle", size=11, color=C_UNIF),
                             name="uniform mesh, ‖v − u‖<sub>1</sub>"))
    fig.add_trace(go.Scatter(x=L, y=e0, mode="markers+text", text=c0, textposition="top left",
                             textfont=dict(color=C_S0, size=13), marker=dict(symbol="square", size=9, color=C_S0),
                             name="MR, ŝ = 0, ‖w − u‖<sub>1</sub>"))
    fig.add_trace(go.Scatter(x=L, y=e1, mode="markers+text", text=c1, textposition="bottom right",
                             textfont=dict(color=C_S1, size=13), marker=dict(symbol="diamond", size=9, color=C_S1),
                             name="MR, ŝ = 1, ‖w − u‖<sub>1</sub>"))
    slope = eu[-1] * 2.0 ** (order * (L[-1] - L))
    fig.add_trace(go.Scatter(x=L, y=slope, mode="lines", line=dict(color="black", width=1.5), opacity=0.35,
                             name=f"slope {order}"))
    fig.update_xaxes(autorange="reversed", tickvals=L, title_text="max level ℓ̄")
    fig.update_yaxes(type="log", exponentformat="e", title_text="L<sup>1</sup> error")
    fig.update_layout(
        title=f"{CASE_TITLES[case]}, order {order} ({SCHEMES[order]}), ε = {float(eps):g}<br>"
              f"<sup>reference: uniform level {ref_level}; labels: compression rates at the final time</sup>",
        height=520, legend=dict(x=0.99, y=0.02, xanchor="right", yanchor="bottom", bgcolor="rgba(255,255,255,0.6)"),
        margin=dict(l=60, r=20, t=80, b=50))
    fig.show()

    if show_table:
        head = ["ℓ̄", "uniform<br>‖v−u‖<sub>1</sub>", "ŝ=0<br>‖w−u‖<sub>1</sub>", "ŝ=0<br>‖w−v‖<sub>1</sub>", "ŝ=0<br>compr.",
                "ŝ=1<br>‖w−u‖<sub>1</sub>", "ŝ=1<br>‖w−v‖<sub>1</sub>", "ŝ=1<br>compr."]
        body = [[r["level"], f"{r['err_unif']:.3e}", f"{r['err_s0']:.3e}", f"{r['diff_s0']:.3e}", f"{r['compr_s0']:.2f}",
                 f"{r['err_s1']:.3e}", f"{r['diff_s1']:.3e}", f"{r['compr_s1']:.2f}"] for r in rows]
        display(HTML(html_table(head, body)))


def html_table(head, body):
    th = "".join(f"<th style='text-align:center;padding:2px 10px'>{h}</th>" for h in head)
    trs = "".join("<tr>" + "".join(f"<td style='text-align:right;padding:2px 10px;font-variant-numeric:tabular-nums'>{c}</td>"
                                   for c in row) + "</tr>" for row in body)
    return f"<table><thead><tr>{th}</tr></thead><tbody>{trs}</tbody></table>"


# --------------------------------------------------------------------------- profiles
def _level_segments(lv: mp.Leaves):
    h = (lv.right - lv.left) / 2.0**lv.level
    xs = np.empty(3 * lv.x.size)
    ys = np.empty(3 * lv.x.size)
    xs[0::3], xs[1::3], xs[2::3] = lv.x - 0.5 * h, lv.x + 0.5 * h, np.nan
    ys[0::3], ys[1::3], ys[2::3] = lv.level, lv.level, np.nan
    return xs, ys


def plot_profiles(case: str, order: int, eps: str | float, shat: int, level: int = 12):
    """Solution, leaf levels and local errors at max level `level`, with a time slider."""
    base, unif, mr = _dirs(case, order, eps)
    ref = _ref(base)
    times = ref["times"]
    files_w = sorted((mr / f"shat{shat}").glob(f"L{level}_ite_*.h5.gz"), key=lambda f: int(f.name.split("_ite_")[1].split(".")[0]))
    files_v = sorted(unif.glob(f"L{level}_ite_*.h5.gz"), key=lambda f: int(f.name.split("_ite_")[1].split(".")[0]))
    nfr = len(files_w)
    if nfr != len(times) or len(files_v) != nfr:
        raise RuntimeError(f"number of frames: {nfr} (adaptive), {len(files_v)} (uniform), {len(times)} (reference)")

    frames = []
    for k in range(nfr):
        lw = mp.read_leaves(files_w[k])
        lv = mp.read_leaves(files_v[k])
        x = mp.cell_centers(lw.left, lw.right, level)
        u = ref[f"frame{k}_L{level}"]
        w = mp.reconstruct(lw)
        v = mp.reconstruct(lv)
        xs, ys = _level_segments(lw)
        f32 = lambda a: np.asarray(a, dtype=np.float32)  # noqa: E731  (halves the size of the page)
        if k == nfr - 1:
            x_last = f32(x)
        frames.append(dict(t=float(times[k]), compr=lw.compression, data=[
            dict(y=f32(u)), dict(y=f32(w)), dict(x=f32(xs), y=f32(ys)), dict(y=f32(w - u)), dict(y=f32(w - v)),
        ]))

    fig = make_subplots(rows=3, cols=1, shared_xaxes=True, vertical_spacing=0.06,
                        subplot_titles=("Solution", "Level of the leaves", "Local errors"))
    last = frames[-1]["data"]
    traces = [
        (go.Scatter(x=x_last, y=last[0]["y"], line=dict(color=C_REF, width=2), name="quasi-exact sol. u"), 1),
        (go.Scatter(x=x_last, y=last[1]["y"], line=dict(color=C_SOL, width=2), name="MR solution w"), 1),
        (go.Scatter(x=last[2]["x"], y=last[2]["y"], mode="lines+markers", line=dict(color=C_S1, width=2),
                    marker=dict(symbol="line-ns", size=6, line=dict(width=1, color=C_S1)), name="leaf level"), 2),
        (go.Scatter(x=x_last, y=last[3]["y"], line=dict(color=C_ERR_REF, width=1.6), name="w − u"), 3),
        (go.Scatter(x=x_last, y=last[4]["y"], line=dict(color=C_ERR_UNIF, width=1.6), name="w − v"), 3),
    ]
    for tr, r in traces:
        fig.add_trace(tr, row=r, col=1)
    last = frames[-1]

    fig.frames = [go.Frame(data=[go.Scatter(**d) for d in fr["data"]], name=f"{fr['t']:.4g}", traces=list(range(5)),
                           layout=dict(title_text=_title(case, order, eps, shat, level, fr))) for fr in frames]
    steps = [dict(method="animate", label=f"{fr['t']:.4g}",
                  args=[[f"{fr['t']:.4g}"], dict(mode="immediate", frame=dict(duration=0, redraw=True),
                                                 transition=dict(duration=0))]) for fr in frames]
    fig.update_layout(
        title_text=_title(case, order, eps, shat, level, last), height=900,
        sliders=[dict(active=nfr - 1, currentvalue=dict(prefix="t = "), steps=steps, pad=dict(t=40))],
        legend=dict(x=1.0, y=1.0, xanchor="right", bgcolor="rgba(255,255,255,0.6)"),
        margin=dict(l=70, r=20, t=90, b=40))
    fig.update_xaxes(range=[-1, 1], dtick=0.2)
    fig.update_xaxes(title_text="x", row=3, col=1)
    fig.update_yaxes(dtick=1, row=2, col=1)
    fig.update_yaxes(exponentformat="e", row=3, col=1)
    fig.show()


def _title(case, order, eps, shat, level, fr):
    return (f"{CASE_TITLES[case]}, order {order}, ε = {float(eps):g}, ŝ = {shat}, ℓ = [{MIN_LEVEL}, {level}]"
            f"<br><sup>t = {fr['t']:.4g}, compression = {fr['compr']:.2f}</sup>")


# --------------------------------------------------------------------------- static figures (paper)
def _convergence_ax(rows, order: int, title: str, ax=None):
    """Errors of the reference scheme and of the MR solutions (s_hat = 0, 1) versus the max level, with the
    compression rates as labels (style of the paper)."""
    import matplotlib.pyplot as plt

    L = np.array([r["level"] for r in rows])
    eu = np.array([r["err_unif"] for r in rows])
    if ax is None:
        _, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.semilogy(L, eu, "o", color="#4C72B0", ms=8, label=r"$\|v^N_{\bar\ell}-u^N_{\bar\ell}\|_1$ unif. mesh", zorder=3)
    for sh, mk, col, txt, off in ((0, "s", "#DD8452", "#9a4a1a", (-6, 7)), (1, "D", "#55A868", "#2d6e3e", (5, -11))):
        e = np.array([r[f"err_s{sh}"] for r in rows])
        c = [r[f"compr_s{sh}"] for r in rows]
        ax.semilogy(L, e, mk, color=col, ms=6 if sh == 0 else 5,
                    label=rf"$\|w^N_{{\bar\ell}}-u^N_{{\bar\ell}}\|_1,\ \hat s={sh}$", zorder=4 + sh)
        for l, ee, cc in zip(L, e, c):
            ax.annotate(f"{cc:.2f}", (l, ee), textcoords="offset points", xytext=off, fontsize=8, color=txt,
                        ha="right" if sh == 0 else "left")
    ax.semilogy(L, eu[-1] * 2.0 ** (order * (L[-1] - L)), "-", color="#999999", lw=1.2, label=f"slope {order}", zorder=1)
    ax.set_xlim(L.max() + 0.6, L.min() - 0.6)
    ax.margins(y=0.12)
    ax.set_xticks(L)
    ax.set_xlabel(r"$\bar\ell$")
    ax.set_ylabel(r"$L_1$ error")
    ax.grid(True, color="#d0d0d0", lw=0.6)
    ax.set_title(title, fontsize=10)
    ax.legend(loc="lower right", fontsize=8)
    return ax


# --------------------------------------------------------------------------- 2D Burgers (Figures 13 to 17)
DATA_2D = DATA / "burgers_2d" / "order01"


def _data_2d(data=None):
    return np.load(Path(data or DATA_2D) / "figures.npz")


def leaves_2d(shat: int, k: int, data=None) -> m2.Leaves2D:
    """Leaves of the adaptive solution at max level 10, s_hat, at t = k/8."""
    d = _data_2d(data)
    f = f"s{shat}_k{k}_"
    return m2.Leaves2D(d[f + "level"].astype(int), d[f + "i"].astype(int), d[f + "j"].astype(int),
                       d[f + "u"].astype(float), int(d["max_level"]), -1.0, 1.0, float(d["times"][k]))


def errors_2d(data=None):
    import csv

    rows = list(csv.DictReader(open(Path(data or DATA_2D) / "errors.csv")))
    return [{k: (int(v) if k == "level" else float(v)) for k, v in r.items()} for r in rows]


def paper_2d_mesh(shat: int, k: int, ax=None, data=None, colorbar: bool = True):
    """Solution on the leaves of the adaptive mesh with isolines (Figs 13 and 16)."""
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    lw = leaves_2d(shat, k, data)
    x0, y0, h = lw.corners()
    verts = np.stack([np.stack([x0, y0], 1), np.stack([x0 + h, y0], 1),
                      np.stack([x0 + h, y0 + h], 1), np.stack([x0, y0 + h], 1)], axis=1)
    if ax is None:
        _, ax = plt.subplots(figsize=(5.4, 4.8))
    pc = PolyCollection(verts, array=lw.u, cmap="viridis", edgecolors=(1, 1, 1, 0.35), linewidths=0.15)
    pc.set_clim(0.0, 1.0)
    ax.add_collection(pc)
    w = m2.reconstruct(lw)
    xc = -1.0 + (np.arange(w.shape[0]) + 0.5) * 2.0 / w.shape[0]
    ax.contour(xc, xc, w.T, levels=np.arange(0.1, 1.0, 0.1), colors="black", linewidths=0.6)
    ax.set_xlim(-1, 1)
    ax.set_ylim(-1, 1)
    ax.set_aspect("equal")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(rf"$t$ = {lw.time:g}, $\hat s$ = {shat}, compression = {lw.compression:.2f}", fontsize=10)
    if colorbar:
        plt.colorbar(pc, ax=ax, shrink=0.85, label="u")
    return ax


def paper_2d_convergence(ax=None, data=None, show_table: bool = True):
    """Errors at T = 1/8 versus the max level (Fig 14)."""
    rows = errors_2d(data)
    ref_level = int(_data_2d(data)["ref_level"])
    ax = _convergence_ax(rows, 1, rf"2D inviscid Burgers, order 1, $\epsilon$ = 1e-3, $T$ = 1/8 "
                                  rf"(reference: level {ref_level})", ax)
    if show_table:
        head = ["ℓ̄", "uniform<br>‖v−u‖<sub>1</sub>", "ŝ=0<br>‖w−u‖<sub>1</sub>", "ŝ=0<br>‖w−v‖<sub>1</sub>", "ŝ=0<br>compr.",
                "ŝ=1<br>‖w−u‖<sub>1</sub>", "ŝ=1<br>‖w−v‖<sub>1</sub>", "ŝ=1<br>compr."]
        body = [[r["level"], f"{r['err_unif']:.3e}", f"{r['err_s0']:.3e}", f"{r['diff_s0']:.3e}", f"{r['compr_s0']:.2f}",
                 f"{r['err_s1']:.3e}", f"{r['diff_s1']:.3e}", f"{r['compr_s1']:.2f}"] for r in rows]
        display(HTML(html_table(head, body)))
    return ax


def paper_2d_diagonal(k: int, reference: bool, ax=None, data=None):
    """Cut of the solutions along the first diagonal (Figs 15 and 17)."""
    import matplotlib.pyplot as plt

    d = _data_2d(data)
    if ax is None:
        _, ax = plt.subplots(figsize=(6.4, 4.0))
    if reference:
        ax.plot(d["ref_diag_s"], d["ref_diag_u"], "-", color="#4C72B0", lw=1.4,
                label=rf"quasi-exact sol. $u^N_{{\bar\ell}}$ (level {int(d['ref_level'])})")
    for sh, mk, col in ((0, "o", "#DD8452"), (1, "D", "#55A868")):
        lw = leaves_2d(sh, k, data)
        s, w = m2.diagonal(m2.reconstruct(lw))
        step = max(1, s.size // 128)
        ax.plot(s, w, mk, color=col, ms=3 if sh == 0 else 2.5, markevery=(sh * step // 2, step),
                label=rf"solution $w^N_{{\bar\ell}}$, $\hat s$ = {sh}")
    ax.set_xlim(-np.sqrt(2), np.sqrt(2))
    ax.set_xlabel(r"distance to the centre along the diagonal $x = y$")
    ax.set_ylabel("Solution")
    ax.grid(True, color="#d0d0d0", lw=0.6)
    ax.legend(loc="upper left", fontsize=8)
    ax.set_title(rf"2D inviscid Burgers, order 1, $\epsilon$ = 1e-3, $\bar\ell$ = {int(d['max_level'])}, "
                 rf"$t$ = {float(d['times'][k]):g}", fontsize=10)
    return ax
