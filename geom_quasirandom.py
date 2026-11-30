import numpy as np

def van_der_corput(n, base=2):
    """
    Generate n terms of a van der Corput sequence in [0, 1).
    """
    seq = np.zeros(n, dtype=float)
    for i in range(n):
        x = i + 1  # start at 1 to avoid all zeros
        vdc = 0.0
        denom = 1.0
        while x > 0:
            x, remainder = divmod(x, base)
            denom *= base
            vdc += remainder / denom
        seq[i] = vdc
    return seq


def quasirandom_offsets(y, width=0.4, nbins=None):
    """
    Compute horizontal offsets for points y using a quasirandom layout
    similar in spirit to ggbeeswarm::geom_quasirandom.

    Parameters
    ----------
    y : array-like
        1D array of y-values (single group/category).
    width : float
        Maximum total horizontal spread (in x-units).
    nbins : int, optional
        Number of vertical bins for density-ish calculation.
        Defaults to round(sqrt(n_points)).

    Returns
    -------
    offsets : np.ndarray
        1D array of x-offsets (same length/order as y).
    """
    y = np.asarray(y, dtype=float)
    offsets = np.zeros_like(y, dtype=float)

    # mask NaNs, operate only on valid values
    mask = ~np.isnan(y)
    y_valid = y[mask]
    if y_valid.size == 0:
        return offsets

    n = y_valid.size
    if nbins is None:
        nbins = max(5, int(round(np.sqrt(n))))

    # vertical bins
    ymin, ymax = y_valid.min(), y_valid.max()
    if ymin == ymax:
        # all points at same y => just place them quasirandomly in full width
        seq = van_der_corput(n) - 0.5   # [-0.5, 0.5)
        offsets[mask] = seq * width
        return offsets

    edges = np.linspace(ymin, ymax, nbins + 1)
    bin_idx = np.digitize(y_valid, edges) - 1
    bin_idx = np.clip(bin_idx, 0, nbins - 1)

    # counts per bin → scale width by relative bin density
    counts = np.bincount(bin_idx, minlength=nbins)
    max_count = counts.max()
    bin_halfwidths = (width / 2.0) * (counts / max_count)  # 0..width/2

    offsets_valid = np.zeros_like(y_valid, dtype=float)

    for b in range(nbins):
        idx = np.where(bin_idx == b)[0]
        if idx.size == 0 or bin_halfwidths[b] == 0.0:
            continue

        # van der Corput in [-0.5, 0.5), scaled by that bin's halfwidth
        seq = van_der_corput(idx.size) - 0.5
        offsets_valid[idx] = seq * (2.0 * bin_halfwidths[b])

    offsets[mask] = offsets_valid
    return offsets

import matplotlib.pyplot as plt

def geom_quasirandom(
    ax,
    data,
    x_col,
    y_col,
    order=None,
    width=0.4,
    nbins=None,
    colors=None,
    alpha=0.7,
    size=10,
    **scatter_kwargs,
):
    """
    Simple ggbeeswarm-style quasirandom scatter for 1D categories.

    Parameters
    ----------
    ax : matplotlib Axes
    data : pandas.DataFrame
    x_col, y_col : str
        Column names for category (x) and value (y).
    order : list, optional
        Order of categories on x-axis. Defaults to sorted unique.
    width, nbins : passed to quasirandom_offsets.
    colors : list, optional
        One color per category in 'order'. If None, let Matplotlib choose.
    alpha, size : appearance params for scatter.
    scatter_kwargs : passed through to ax.scatter.
    """
    import numpy as np

    if order is None:
        order = list(dict.fromkeys(data[x_col]))  # preserve first-seen order

    x_positions = np.arange(len(order))

    for i, cat in enumerate(order):
        sub = data.loc[data[x_col] == cat, y_col].dropna()
        if sub.empty:
            continue

        vals = sub.values
        dx = quasirandom_offsets(vals, width=width, nbins=nbins)
        x_base = np.full_like(vals, x_positions[i], dtype=float)

        color = None
        if colors is not None and i < len(colors):
            color = colors[i]

        ax.scatter(
            x_base + dx,
            vals,
            alpha=alpha,
            s=size,
            color=color,
            edgecolors="none",
            **scatter_kwargs,
        )

    ax.set_xticks(x_positions)
    ax.set_xticklabels(order)

