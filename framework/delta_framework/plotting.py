"""Shared figure style (serif text, thin marks, validated categorical palette)."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

C = dict(blue='#257de0', orange='#f47230', aqua='#00b894', yellow='#f2a600', magenta='#ee7fac',
         green='#008a17', violet='#6a4ce2', red='#ec4647', ink='#191919', ink2='#666666', grid='#e3e3e3')


def style():
    plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'stix', 'font.size': 9,
                         'axes.linewidth': 0.6, 'axes.edgecolor': '#666666', 'xtick.color': '#444444',
                         'ytick.color': '#444444', 'axes.labelcolor': '#191919', 'legend.frameon': False,
                         'savefig.dpi': 400})


def grid(ax):
    ax.grid(True, color=C['grid'], lw=0.5); ax.set_axisbelow(True)
    for s in ['top', 'right']:
        ax.spines[s].set_visible(False)


def save(fig, path_no_ext):
    fig.savefig(path_no_ext + '.png'); fig.savefig(path_no_ext + '.pdf')
