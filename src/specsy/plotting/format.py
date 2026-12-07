from logging import getLogger

_logger = getLogger('SpecSy')

from pathlib import Path
from lime.io import load_cfg
from lime.tools import au
from lime.plotting.format import Themer


# SpecSy figure labels and color configuration file
theme_file = Path(__file__).resolve().parent/'specsy_theme.toml'


# Variables with the plot format parameters
theme = Themer.from_toml(theme_file)
plot_vars = load_cfg(theme_file, fit_cfg_suffix=None)['display_variables']


def parameter_notation(param, mean, std, library='latex'):

    # Label for the plot
    if mean > 10:
        label = r'{} = ${:.0f}$$\pm${:.0f}'.format(plot_vars[library][param], mean, std)
    else:
        label = r'{} = ${:.3f}$$\pm${:.3f}'.format(plot_vars[library][param], mean, std)

    return label


def numberStringFormat(value, cifras = 4):
    if value > 0.001:
        newFormat = f'{value:.{cifras}f}'
    else:
        newFormat = f'{value:.{cifras}e}'

    return newFormat
