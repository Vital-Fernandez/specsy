import inspect
import json
from logging import getLogger
from numbers import Number
from pathlib import Path
from dataclasses import dataclass, field, fields, replace

import numpy as np

from lime.tools import au

from specsy.io import SpecSyError, specsy_cfg
from specsy.variables import Q_LIMITS_LAMBDA, HC_CGS


_logger = getLogger('SpecSy')

# Stellar synthesis configuration: [stellar.continuum.stellar_synthesis] section of the specsy_cfg TOML
SYNTHESIS_CFG = specsy_cfg['stellar']['continuum']['stellar_synthesis']

PARAM_NAMES = tuple(SYNTHESIS_CFG['param_names'])
POP_NAMES = tuple(SYNTHESIS_CFG['pop_names'])
MCMC_SAMPLERS = tuple(SYNTHESIS_CFG['mcmc_samplers'])

# Labels for the different types of analysis that are stored in the trace: single population, age-Z grid and two
# populations
ANALYSIS_TYPES = dict(SYNTHESIS_CFG['analysis_types'])
_missing_types = [key for key in ('single', 'grid', 'double') if key not in ANALYSIS_TYPES]
if _missing_types:
    raise SpecSyError(f'The [stellar.continuum.stellar_synthesis.analysis_types] configuration is missing the '
                      f'{_missing_types} labels. Found: {ANALYSIS_TYPES}')
MCMC_TYPES = (ANALYSIS_TYPES['single'], ANALYSIS_TYPES['double'])

# Parameters fitted at each node of the age-Z grid one
GRID_FREE_PARAMS = tuple(SYNTHESIS_CFG['grid_free_params'])
GRID_MAX_BANDS = int(SYNTHESIS_CFG['grid_max_bands'])
GRID_WEIGHTINGS = tuple(SYNTHESIS_CFG['grid_weightings'])

# log10(M/Msun) limits of the automatic log(A) prior bounds
LOG_MASS_BOUNDS = tuple(float(v) for v in SYNTHESIS_CFG['log_mass_bounds'])

# Trace group with the sampling configuration (StellarSynthesis.sample) and the PyMC run attributes copied from the
# posterior into the summary
SAMPLING_GROUP = 'sampling'
PYMC_RUN_ATTRS = ('tuning_steps', 'inference_library_version')


# ----------------- Trace accessors -----------------

def analysis_type(idata):
    """
    Analysis stored in a trace. Traces without the attribute are single-population MCMC ones. Traces still without
    outputs (while they are parsed) are MCMC ones: double-population if the posterior has a 'pop' dimension.
    """
    outputs = getattr(idata, 'outputs', None)
    if outputs is not None:
        return outputs.attrs.get('analysis_type', ANALYSIS_TYPES['single'])
    post = getattr(idata, 'posterior', None)
    return ANALYSIS_TYPES['double'] if (post is not None) and ('pop' in post.dims) else ANALYSIS_TYPES['single']


def _require_mcmc(idata, caller, allowed=(ANALYSIS_TYPES['single'],)):
    """Error for the posterior summaries without meaning for this trace's analysis: an age-Z grid trace (one draw per
    grid node) or, for the single-population summaries, a double-population trace."""
    a_type = analysis_type(idata)
    if a_type not in allowed:
        detail = (': its posterior has one draw per grid node, sorted by increasing chi2 (sample_stats "chi2" and '
                  '"chi2_red").') if a_type == ANALYSIS_TYPES['grid'] else '.'
        raise SpecSyError(f'{caller} needs a {" or ".join(allowed)} trace, but this one is a "{a_type}" '
                          f'analysis{detail}')
    return


def pop_names(idata):
    """Population labels of a trace: the 'pop' coordinate of a double-population posterior, ['pop1'] otherwise."""
    post = idata.posterior
    return [str(pop) for pop in post['pop'].values] if 'pop' in post.dims else [POP_NAMES[0]]


def posterior_thetas(idata, names=PARAM_NAMES):
    """Posterior samples as a (chain, draw, pop, param) array (pop has size 1 for a single population)."""
    theta = np.stack([idata.posterior[name].values for name in names], axis=-1)
    return theta if theta.ndim == 4 else theta[:, :, None, :]


def flat_samples(idata):
    post = idata.posterior
    return np.column_stack([post[name].values.ravel() for name in PARAM_NAMES])


# ----------------- Sampling configuration -----------------

def _json_default(value):
    """JSON fallback: arrays -> lists, numpy scalars -> python scalars, anything else (step objects, generators) -> str."""
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    return str(value)


def encode_attr(value):
    """netCDF-safe attribute: None -> 'None', bool -> int, dicts/lists/arrays -> JSON string, other objects -> str."""
    if value is None:
        return 'None'
    if isinstance(value, (bool, np.bool_)):
        return int(value)
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, (dict, list, tuple, np.ndarray)):
        return json.dumps(value, default=_json_default)
    return value if isinstance(value, (str, Number)) else str(value)


def decode_attr(value):
    """Inverse of encode_attr: 'None' -> None, JSON dicts/lists -> python objects, numpy scalars -> python scalars."""
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, str):
        if value == 'None':
            return None
        if value[:1] in ('{', '['):
            try:
                return json.loads(value)
            except json.JSONDecodeError:
                return value
    return value


def sampling_config(idata):
    """
    Sampling configuration of a trace ({name: value}): the StellarSynthesis.sample arguments in the SAMPLING_GROUP
    group plus the PYMC_RUN_ATTRS of the posterior (e.g. the tuning_steps). Empty for traces without them.
    """
    cfg = {}
    if SAMPLING_GROUP in idata.children:
        cfg.update({key: decode_attr(value) for key, value in idata[SAMPLING_GROUP].attrs.items()})

    post_attrs = idata.posterior.attrs if 'posterior' in idata.children else {}
    cfg.update({key: decode_attr(post_attrs[key]) for key in PYMC_RUN_ATTRS if key in post_attrs})

    return cfg


def save_summary(df, fname, header='Sampling configuration'):
    """
    Saves a summary table followed by its df.attrs as commented lines ('# key = value'). A .csv file is written with
    to_csv and any other extension as a fixed-width text table (to_string). Read it back with
    pd.read_csv(fname, comment='#', index_col=0) or pd.read_csv(fname, sep=r'\\s+', comment='#').
    """
    fname = Path(fname)
    if not fname.parent.exists():
        raise SpecSyError(f'Output folder not found: {fname.parent}')

    table = df.to_csv() if fname.suffix.lower() == '.csv' else df.to_string()
    lines = [table.rstrip('\n')]
    if df.attrs:
        lines += [f'# {header}'] + [f'# {key} = {encode_attr(value)}' for key, value in df.attrs.items()]
    else:
        _logger.warning(f'The summary has no sampling configuration (df.attrs): only the table is saved in {fname}.')

    fname.write_text('\n'.join(lines) + '\n')

    return


# ----------------- Input parsing -----------------

def bounds_array(prior_bounds):

    """
    (4, 2) prior bounds in PARAM_NAMES order from a user or configuration value. The log(A) row may be missing (3 rows),
    None, empty or [nan, nan] (TOML has no null: write nan or leave the row out). A missing log(A) row is returned as
    NaN, to be completed by StellarSynthesis._fill_amplitude_bounds.
    """

    rows = list(prior_bounds)
    if len(rows) == len(PARAM_NAMES) - 1:
        rows.append(None)
    if len(rows) != len(PARAM_NAMES):
        raise SpecSyError(f'The prior bounds need {len(PARAM_NAMES)} (lower, upper) rows in {PARAM_NAMES} order (the '
                          f'log_A one can be left out), received {len(rows)}: {prior_bounds}')

    bounds = np.full((len(PARAM_NAMES), 2), np.nan)
    for i, row in enumerate(rows):
        if (row is not None) and (np.size(row) > 0):
            row = np.asarray(row, dtype=float)
            if row.shape != (2,):
                raise SpecSyError(f'The {PARAM_NAMES[i]} prior bounds must be a (lower, upper) pair, received: {row}')
            bounds[i] = row

    # Only the amplitude can be left out, and then with both limits
    missing = np.isnan(bounds)
    bad = [PARAM_NAMES[i] for i in range(len(PARAM_NAMES)) if missing[i].any() and (i != 3 or not missing[i].all())]
    if bad:
        raise SpecSyError(f'The prior bounds of {bad} are missing or incomplete: only the log_A row can be left out '
                          f'(both limits), received: {prior_bounds}')

    return bounds


# ----------------- Physical conversions -----------------

def log_ionizing_photons(wave_arr, flux_arr, units_wave, units_flux, lambda_limit=Q_LIMITS_LAMBDA['HI']):

    """
    Logarithm of the photon rate blueward of a wavelength limit.

    Computes the number of photons per second emitted below `lambda_limit` by a spectrum given as a luminosity
    per unit wavelength:

    .. math::  Q = \\int_0^{\\lambda_{lim}} L_\\lambda \\, \\frac{\\lambda}{hc} \\, d\\lambda

    The integral is evaluated with the trapezoidal rule and stops exactly at `lambda_limit`, using the flux
    linearly interpolated at that wavelength. The units are not converted: the spectrum must be in Angstroms and
    solar luminosities per Angstrom (the BPASS convention).

    Parameters
    ----------
    wave_arr : array_like
        Wavelength array in ascending order, in Angstroms.
    flux_arr : array_like
        Luminosity per unit wavelength in Lsun / Angstrom. It must have the same length as `wave_arr`.
    units_wave : str or astropy.units.Unit
        Units of `wave_arr`. It must be Angstrom.
    units_flux : str or astropy.units.Unit
        Units of `flux_arr`. It must be Lsun / Angstrom.
    lambda_limit : float, optional
        Wavelength limit in Angstroms. The default is the hydrogen ionization edge (911.753 Å).

    Returns
    -------
    float
        log10 of the photon rate Q in s^-1, or -inf if the spectrum has no flux below `lambda_limit`.

    Raises
    ------
    SpecSyError
        If a unit is not a valid astropy unit or is not Angstrom (wavelength) or Lsun / Angstrom (flux), or if
        `wave_arr` starts redward of `lambda_limit`.

    Notes
    -----
    The flux below the first wavelength of the grid is taken as zero, so the result is a lower limit if the
    spectrum does not reach the ionizing regime of interest. NaN values in `flux_arr` give -inf.

    Examples
    --------
    >>> log_q = log_ionizing_photons(wave, flux, 'Angstrom', 'Lsun / Angstrom')
    >>> log_q_he = log_ionizing_photons(wave, flux, 'Angstrom', 'Lsun / Angstrom', lambda_limit=Q_LIMITS_LAMBDA['HeII'])
    """

    # The units are not converted: they must be Å and Lsun/Å
    for name, unit, expected in (('units_wave', units_wave, au.AA), ('units_flux', units_flux, au.Lsun / au.AA)):
        try:
            unit = au.Unit(unit)
        except (ValueError, TypeError) as e:
            raise SpecSyError(f'The {name} "{unit}" is not a valid astropy unit: {e}')
        if unit != expected:
            raise SpecSyError(f'The {name} "{unit}" is not "{expected}". The units are not converted: '
                              f'please provide the spectrum in {expected}.')

    if wave_arr[0] >= lambda_limit:
        raise SpecSyError(f'The spectrum starts at {wave_arr[0]:.1f} Å, redward of the {lambda_limit:.1f} Å edge. '
                          f'Please compute Q before cropping the wavelength range.')

    # Integrate up to the edge exactly
    mask = wave_arr < lambda_limit
    wave_int = np.append(wave_arr[mask], lambda_limit)
    flux_int = np.append(flux_arr[mask], np.interp(lambda_limit, wave_arr, flux_arr))

    # Number of ionization photons: Lsun -> erg/s, and 1e-8 takes the lambda in hc/lambda from Å to cm
    q_ion = np.trapezoid(flux_int * wave_int, wave_int) * au.Lsun.to(au.erg / au.s) * au.AA.to(au.cm) / HC_CGS

    return np.log10(q_ion) if q_ion > 0 else -np.inf


def log_mass_offset(units_flux, mass_ref=1e6, distance_mpc=None):

    """
    Constant that turns the fitted amplitude into a stellar mass: log10(M/Msun) = log(A) + offset. The SSP models are
    in Lsun/A for `mass_ref` Msun, so for an observation in luminosity units the offset is log10(mass_ref) (times the
    unit conversion to Lsun/A), while for a flux density it also needs the distance [Mpc]: 4 pi d^2 / Lsun. Returns
    None if the units are neither a luminosity nor a flux density, or a flux density without a distance.
    """

    try:
        unit = au.Unit(units_flux)
    except (ValueError, TypeError):
        _logger.warning(f'The flux units "{units_flux}" are not a valid astropy unit: the amplitude cannot be '
                        f'converted into a stellar mass.')
        return None

    if unit.is_equivalent(au.Lsun / au.AA):
        k = (1 * unit).to(au.Lsun / au.AA).value

    elif unit.is_equivalent(au.erg / au.s / au.cm ** 2 / au.AA):
        if distance_mpc is None:
            return None
        k = (4 * np.pi * (distance_mpc * au.Mpc) ** 2 * unit).to(au.Lsun / au.AA).value

    else:
        return None

    return float(np.log10(mass_ref * k))


def trace_log_mass_offset(idata):
    """log_mass_offset of a trace, from its inputs attributes (traces without them: 1e6 Msun models, no distance)."""
    attrs = idata.inputs.attrs
    return log_mass_offset(attrs['units_flux'], attrs.get('mass_ref', 1e6), attrs.get('distance_mpc'))


def truth_to_params(truth_dict, log_m_offset=6.0):
    """Simulation truth (log_age, metallicity, ebv, mass [Msun]) -> {param name: value} in the sampled parameters.
    log(A) = log10(mass) - log_m_offset (default: luminosity units with 1e6 Msun models, see log_mass_offset)."""
    return {'log_age': float(truth_dict['log_age']), 'log_Z': float(np.log10(truth_dict['metallicity'])),
            'ebv': float(truth_dict['ebv']), 'log_A': float(np.log10(truth_dict['mass']) - log_m_offset)}


def truth_array(truth_dict, n_pop=1, log_m_offset=6.0):
    """
    Simulation truth in the sampled parameters: a (param,) array from a {log_age, metallicity, ebv, mass} dict or, for
    n_pop > 1, a (pop, param) array from a dict with one such dict per population ('pop1', 'pop2'). The mass becomes
    log(A) with `log_m_offset` (see log_mass_offset).
    """
    if n_pop == 1:
        return np.array([truth_to_params(truth_dict, log_m_offset)[name] for name in PARAM_NAMES])
    return np.array([[truth_to_params(truth_dict[pop], log_m_offset)[name] for name in PARAM_NAMES]
                     for pop in POP_NAMES[:n_pop]])


def _truth_offset(offset):
    """Mass -> log(A) offset of the true values: the default (1e6 Msun models in luminosity units) if the trace one
    cannot be computed (flux units without a distance)."""
    return 6.0 if offset is None else offset


# ----------------- Model grid -----------------

@dataclass(eq=False)
class SSPGrid:

    """
    Everything needed to evaluate the nearest-node SSP model: observation, extinction transmission, the (visited or
    full) grid fluxes with their (log age, log10 Z) node coordinates, the full age/Z axes and the prior bounds.

    It is built by StellarSynthesis.prepare_inputs (full grid), reduced to the posterior-visited nodes with `subset` for
    storage, and rebuilt from a saved trace with `from_idata`. The same lookup/model code is therefore used while
    sampling and when post-processing.

    Fields
    ------
    grid_flux : (n_node, n_pixel) total model flux per node (stellar + nebular if the latter was fitted), Lsun/A.
    grid_neb  : (n_node, n_pixel) nebular part of grid_flux, or None if it was not fitted.
    age_node, z_node : (n_node,) log(age) and log10(Z) of each row of grid_flux.
    age_log, z_log   : full ascending axes (unique node values); node_idx[i_z, i_age] gives the row (-1 = missing).
    bounds : (4, 2) prior limits in PARAM_NAMES order, or (pop, 4, 2) for a multi-population fit (the populations
             share the grid, so a draw of every population is evaluated with the same rows/model code).

    Dict-style access (grid['wave']) is kept so code written for the former dict returned by ssp_inputs still works.
    """

    wave: np.ndarray
    lum: np.ndarray
    lum_err: np.ndarray
    mask: np.ndarray
    red_corr: np.ndarray
    grid_flux: np.ndarray
    age_node: np.ndarray
    z_node: np.ndarray
    age_log: np.ndarray
    z_log: np.ndarray
    bounds: np.ndarray
    grid_neb: np.ndarray = None
    red_law: str = 'CCM'
    r_v: float = 3.1
    node_idx: np.ndarray = field(init=False, repr=False)

    def __post_init__(self):

        for name in ('wave', 'lum', 'lum_err', 'red_corr', 'grid_flux', 'age_node', 'z_node', 'age_log', 'z_log',
                     'bounds'):
            setattr(self, name, np.asarray(getattr(self, name), dtype=float))
        self.mask = np.asarray(self.mask, dtype=bool)
        if self.grid_neb is not None:
            self.grid_neb = np.asarray(self.grid_neb, dtype=float)

        # Flux row of each (Z, age) cell, -1 for combinations missing in the grid (nodes are taken from the axes,
        # so the matches are exact)
        i_z = np.searchsorted(self.z_log, self.z_node)
        i_age = np.searchsorted(self.age_log, self.age_node)
        self.node_idx = np.full((self.z_log.size, self.age_log.size), -1, dtype=int)
        self.node_idx[i_z, i_age] = np.arange(self.age_node.size)

        return

    def __getitem__(self, key):
        return getattr(self, key)

    @property
    def add_nebular(self):
        return self.grid_neb is not None

    def rows(self, log_age, log_met):
        """Flux row of the grid node nearest to each (log_age, log_met), -1 if the combination is missing."""
        return self.node_idx[self._nearest(self.z_log, log_met), self._nearest(self.age_log, log_age)]

    def model(self, theta):
        """Rescaled, reddened model of the node nearest to theta (None if the node is missing from the grid)."""
        log_age, log_met, ebv, log_amp = theta
        row = int(self.rows(log_age, log_met)[0])
        return None if row < 0 else np.power(10.0, log_amp) * self.grid_flux[row] * np.power(self.red_corr, ebv)

    def model_sum(self, thetas):
        """Sum of the rescaled, reddened models of the populations in `thetas` (pop, param) (None if a node is
        missing). With a single theta (param,) it is the same as `model`."""
        thetas = np.atleast_2d(np.asarray(thetas, dtype=float))
        rows = self.rows(thetas[:, 0], thetas[:, 1])
        if (rows < 0).any():
            return None
        scale = np.power(10.0, thetas[:, 3, None]) * np.power(self.red_corr, thetas[:, 2, None])
        return np.sum(scale * self.grid_flux[rows], axis=0)

    def components(self, theta):
        """Stellar and nebular parts of the rescaled, reddened model (nebular is None if it was not fitted)."""
        log_age, log_met, ebv, log_amp = theta
        row = int(self.rows(log_age, log_met)[0])
        if row < 0:
            return None, None

        scale = np.power(10.0, log_amp) * np.power(self.red_corr, ebv)
        total = scale * self.grid_flux[row]
        if self.grid_neb is None:
            return total, None

        neb = scale * self.grid_neb[row]
        return total - neb, neb

    def subset(self, rows):
        """Copy keeping only the given flux rows (e.g. the nodes visited by the posterior); axes are unchanged."""
        return replace(self, grid_flux=self.grid_flux[rows], age_node=self.age_node[rows], z_node=self.z_node[rows],
                       grid_neb=None if self.grid_neb is None else self.grid_neb[rows])

    @classmethod
    def from_idata(cls, idata):
        """Rebuilds the grid from the inputs group of a trace."""
        cd = idata.inputs
        return cls(wave=cd['wave'].values, lum=cd['lum'].values, lum_err=cd['lum_err'].values,
                   mask=cd['mask'].values, red_corr=cd['red_corr'].values, grid_flux=cd['grid_flux'].values,
                   age_node=cd['age_node'].values, z_node=cd['z_node'].values,
                   age_log=cd['age_axis'].values, z_log=cd['z_axis'].values, bounds=cd['bounds'].values,
                   grid_neb=cd['grid_neb'].values if 'grid_neb' in cd else None,
                   red_law=cd.attrs['red_law'], r_v=cd.attrs['r_v'])

    @staticmethod
    def _nearest(axis, x):
        """Vectorized nearest-node lookup: index of the axis value nearest to each x (ties go to the upper node)."""
        x = np.atleast_1d(np.asarray(x, dtype=float))
        if axis.size == 1:
            return np.zeros(x.size, dtype=int)
        i = np.clip(np.searchsorted(axis, x, side='left'), 1, axis.size - 1)
        return i - ((x - axis[i - 1]) < (axis[i] - x)).astype(int)


def _cell_widths(grid, lo, hi):
    """Width of each node's nearest-neighbour cell inside [lo, hi] = the implicit prior mass of that node."""
    if grid.size == 1:
        return np.array([hi - lo], dtype=float)
    edges = np.clip(np.concatenate([[lo], 0.5 * (grid[1:] + grid[:-1]), [hi]]), lo, hi)
    return np.diff(edges)


def _reachable_nodes(d, bounds):
    """Grid rows whose nearest-neighbour (age, Z) cell intersects the age-Z box of `bounds` (4, 2): the nodes a
    population with those bounds can visit."""
    (t_lo, t_hi), (z_lo, z_hi) = bounds[0], bounds[1]
    i_age = np.searchsorted(d.age_log, d.age_node)
    i_z = np.searchsorted(d.z_log, d.z_node)
    return (_cell_widths(d.age_log, t_lo, t_hi) > 0)[i_age] & (_cell_widths(d.z_log, z_lo, z_hi) > 0)[i_z]


# ----------------- PyMC sampler configuration -----------------

# Configuration section of each MCMC analysis: [stellar.continuum.stellar_synthesis.<population>.<section>]
POP_SECTIONS = {ANALYSIS_TYPES['single']: 'single_population', ANALYSIS_TYPES['double']: 'double_population'}

# cores = "auto": 1 for the samplers that run all the chains in one process, AUTO_CORES_DEFAULT otherwise
AUTO_CORES = {'DEMetropolis': 1, 'DEMetropolisZ': 1}
AUTO_CORES_DEFAULT = 4

# Arguments set by StellarSynthesis.sample and build_step: they cannot come from step_kwargs or sample_kwargs
_STEP_RESERVED = ('vars', 'S', 'model')
_SAMPLE_RESERVED = ('draws', 'tune', 'chains', 'cores', 'initvals', 'random_seed', 'step')

# SamplerConfig fields without a default: they must come from the configuration, the cfg dict or the arguments
_REQUIRED_FIELDS = ('sampler', 'n_walkers', 'draws', 'tune', 'cores', 'spread', 'step_scale', 'band_draws')


def config_section(analysis, section, user_cfg=None, keys=None, **overrides):

    """
    Values of the [stellar.continuum.stellar_synthesis.<population>.<section>] configuration updated, in this order,
    with the `user_cfg` dict (e.g. the TOML section of a run) and the `overrides` that are not None. Dict values
    (step_kwargs, sample_kwargs) are merged key by key, the rest are replaced. `keys` are the accepted keys (default:
    those of the configuration section): any other one raises an error.
    """

    if analysis not in POP_SECTIONS:
        raise SpecSyError(f'The analysis "{analysis}" has no sampling configuration. Available: {list(POP_SECTIONS)}')

    path = f'stellar.continuum.stellar_synthesis.{POP_SECTIONS[analysis]}.{section}'
    defaults = SYNTHESIS_CFG.get(POP_SECTIONS[analysis], {}).get(section)
    if defaults is None:
        raise SpecSyError(f'The [{path}] configuration section is missing.')

    values = {key: dict(value) if isinstance(value, dict) else value for key, value in defaults.items()}
    keys = set(values) if keys is None else set(keys)

    updates = (('cfg', dict(user_cfg or {})),
               ('arguments', {key: value for key, value in overrides.items() if value is not None}))
    for source, update in updates:
        unknown = sorted(set(update) - keys)
        if unknown:
            raise SpecSyError(f'The {source} keys {unknown} are not recognized by the [{path}] configuration. '
                              f'Available: {sorted(keys)}')
        for key, value in update.items():
            both_dicts = isinstance(values.get(key), dict) and isinstance(value, dict)
            values[key] = {**values[key], **value} if both_dicts else value

    return values


@dataclass
class SamplerConfig:

    """
    PyMC sampling configuration of a stellar synthesis fit.

    sampler       : PyMC step class (one of MCMC_SAMPLERS).
    n_walkers     : number of chains (pm.sample chains).
    draws, tune   : draws kept and tuning steps per chain.
    cores         : pm.sample processes. "auto": AUTO_CORES[sampler], AUTO_CORES_DEFAULT for the others.
    spread        : relative dispersion of the initial walkers around p0 (truncated normals, see sample_truncnorm).
    step_scale    : proposal scale S of the step (see step_scales): a float (relative to |p0|), a {param: value} dict
                    with absolute values, or "pymc" for the PyMC default.
    band_draws    : posterior draws of the predictive band in the outputs.
    step_kwargs   : extra arguments of the step class (e.g. lamb, tune, tune_interval).
    sample_kwargs : extra arguments of pm.sample (e.g. progressbar).
    rng_seed      : seed of the initial walkers and pm.sample (None: random).
    """

    sampler: str
    n_walkers: int
    draws: int
    tune: int
    cores: int | str
    spread: float
    step_scale: float | dict | str
    band_draws: int
    step_kwargs: dict = field(default_factory=dict)
    sample_kwargs: dict = field(default_factory=dict)
    rng_seed: int | None = None

    def __post_init__(self):

        if self.sampler not in MCMC_SAMPLERS:
            raise SpecSyError(f'MCMC sampler "{self.sampler}" is not recognized. Available samplers: {MCMC_SAMPLERS}')

        if self.cores == 'auto':
            self.cores = AUTO_CORES.get(self.sampler, AUTO_CORES_DEFAULT)

        # step_scale: "pymc", a positive float or one value per parameter
        if isinstance(self.step_scale, str):
            if self.step_scale != 'pymc':
                raise SpecSyError(f'The step_scale "{self.step_scale}" is not recognized: use a float, a '
                                  f'{{param: value}} dict or "pymc".')
        elif isinstance(self.step_scale, dict):
            if set(self.step_scale) != set(PARAM_NAMES):
                raise SpecSyError(f'The step_scale dict needs one value per parameter {PARAM_NAMES}, received: '
                                  f'{list(self.step_scale)}')
        elif not self.step_scale > 0:
            raise SpecSyError(f'The step_scale must be positive, received: {self.step_scale}')

        # Arguments set by the code
        for name, kwargs, reserved, hint in (('step_kwargs', self.step_kwargs, _STEP_RESERVED, 'step_scale'),
                                             ('sample_kwargs', self.sample_kwargs, _SAMPLE_RESERVED,
                                              'the sampling configuration')):
            clash = sorted(set(kwargs) & set(reserved))
            if clash:
                raise SpecSyError(f'The {name} {clash} are set by the code: use {hint} instead.')

        return

    @classmethod
    def from_cfg(cls, analysis, cfg=None, **overrides):
        """Configuration of `analysis`: the [...<population>.sampling] defaults updated with the `cfg` dict and the
        `overrides` that are not None (see config_section)."""

        keys = [f.name for f in fields(cls)]
        values = config_section(analysis, 'sampling', cfg, keys=keys, **overrides)

        missing = [name for name in _REQUIRED_FIELDS if name not in values]
        if missing:
            raise SpecSyError(f'The sampling configuration of "{analysis}" is missing {missing}: add them to the '
                              f'[stellar.continuum.stellar_synthesis.{POP_SECTIONS[analysis]}.sampling] section or '
                              f'pass them to sample.')

        return cls(**values)


def step_scales(p0, step_scale):

    """
    Proposal scale of each sampled parameter as {name: (pop,) array} from `p0` (param,) or (pop, param):
      - float : step_scale * |p0|, and step_scale itself where p0 = 0 (e.g. log(A) = 0).
      - dict  : the given absolute {name: value}; a scalar value is shared by the populations.
    """

    p0 = np.atleast_2d(np.asarray(p0, dtype=float))                                   # (pop, param)
    n_pop = p0.shape[0]

    if isinstance(step_scale, dict):
        return {name: np.broadcast_to(np.asarray(step_scale[name], dtype=float), (n_pop,)).copy()
                for name in PARAM_NAMES}

    scales = {}
    for i, name in enumerate(PARAM_NAMES):
        relative = step_scale * np.abs(p0[:, i])
        scales[name] = np.where(relative > 0, relative, step_scale)

    return scales


def build_step(model, config, p0):

    """
    PyMC step of `config.sampler` for every free variable of `model`. With a numeric or dict step_scale, the proposal
    scale vector S is assembled variable by variable in the order of the `vars` given to the step, which is the order
    PyMC uses to flatten the model point into the proposal vector:

        vars = [log_age, log_Z, ebv, log_A]                               (one population)
        S    = [S_log_age, S_log_Z, S_ebv, S_log_A]
        S    = [S_log_age[pop1], S_log_age[pop2], S_log_Z[pop1], ...]     (two populations)

    `p0` is the (shifted) initial values of the walkers, (param,) or (pop, param).
    """

    import pymc as pm                     # local: ssp.py and pSSP.py import this module without PyMC

    step_class = getattr(pm, config.sampler)

    # Free variables (no transforms: the value variables have the names of the parameters)
    rvs = model.free_RVs
    value_vars = [model.rvs_to_values[rv] for rv in rvs]

    # PyMC default proposal scale
    if config.step_scale == 'pymc':
        _logger.info(f'{config.sampler} step with the PyMC default proposal scale.')
        return step_class(vars=value_vars, model=model, **config.step_kwargs)

    if 'S' not in inspect.signature(step_class).parameters:
        raise SpecSyError(f'The {config.sampler} step has no proposal scale S: use step_scale="pymc".')

    # Proposal scale of each parameter and its size in the model (1, or one entry per population)
    scales = step_scales(p0, config.step_scale)
    point = model.initial_point()

    S_blocks = []
    for rv, value_var in zip(rvs, value_vars):
        scale, n_model = scales[rv.name], point[value_var.name].size
        if scale.size != n_model:
            raise SpecSyError(f'The proposal scale of {rv.name} has {scale.size} values but the model variable has '
                              f'{n_model}.')
        S_blocks.append(scale)
    S = np.concatenate(S_blocks)

    _logger.info(f'{config.sampler} proposal scale S: '
                 + ', '.join(f'{rv.name}={np.array2string(s, precision=4)}' for rv, s in zip(rvs, S_blocks)))

    return step_class(vars=value_vars, S=S, model=model, **config.step_kwargs)