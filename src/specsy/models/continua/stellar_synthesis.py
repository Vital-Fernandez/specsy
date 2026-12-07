from logging import getLogger

_logger = getLogger('SpecSy')

from dataclasses import asdict
from functools import partial
from time import perf_counter

import numpy as np
import pandas as pd
import pymc as pm
import pytensor.tensor as pt
from pytensor.compile.ops import wrap_py
from scipy.stats import truncnorm

import arviz as az
import xarray as xr

from specsy.io import SpecSyError, specsy_cfg
from specsy.models.continua.nebular_continuum import nebular_continuum, ion_table_log_q, load_ionization_frame, NEB_GAMMA_WAVE, NEB_GAMMA_COEF
from specsy.models.continua.continua_tools import (PARAM_NAMES, POP_NAMES, ANALYSIS_TYPES, MCMC_TYPES,
                                                   GRID_FREE_PARAMS, GRID_MAX_BANDS, GRID_WEIGHTINGS, LOG_MASS_BOUNDS,
                                                   SSPGrid, analysis_type, _require_mcmc, pop_names, posterior_thetas,
                                                   flat_samples, bounds_array, log_mass_offset, trace_log_mass_offset,
                                                   truth_array, _truth_offset, _cell_widths, _reachable_nodes,
                                                   SAMPLING_GROUP, encode_attr, sampling_config, save_summary,
                                                   SamplerConfig, config_section, build_step)
from specsy.models.extinction import extinction_curve, DEFAULT_RV
from specsy.plotting.pSSP import plot_prepare_diagnostic


def sample_truncnorm(mu, lower, upper, n, stellar_binaries, spread=0.10, ebv_zero=0.5, seed=None, atol=1e-6,
                     label=''):

    mu = np.array(mu, dtype=float)
    lower, upper = np.asarray(lower, float), np.asarray(upper, float)
    mu_in = mu.copy()

    # log(age) and log10(Z): a value on the edge node (inside the bounds) moves one node inwards
    grids = (np.asarray(stellar_binaries.ages, float), np.log10(np.asarray(stellar_binaries.metallicities, float)))
    for i, grid in enumerate(grids):
        nodes = grid[(grid >= lower[i] - atol) & (grid <= upper[i] + atol)]
        if nodes.size > 1:
            idx = SSPGrid._nearest(nodes, mu[i])[0]
            mu[i] = nodes[1] if idx == 0 else nodes[-2] if idx == nodes.size - 1 else mu[i]

    # E(B-V) at zero
    if np.isclose(mu[2], 0.0, atol=atol):
        mu[2] = ebv_zero

    # log(A) on a prior limit: one unit inwards
    if np.isclose(mu[3], lower[3], atol=atol):
        mu[3] = lower[3] + 1
    elif np.isclose(mu[3], upper[3], atol=atol):
        mu[3] = upper[3] - 1

    moved = np.flatnonzero(mu != mu_in)
    if moved.size:
        _logger.info(f'Initial values{label} moved from the grid/prior edges: '
                     + ', '.join(f'{PARAM_NAMES[i]} {mu_in[i]:.4f} -> {mu[i]:.4f}' for i in moved))

    # Relative spread, absolute fallback for parameters still at zero (e.g. log(A) = 0)
    sigma = spread * np.abs(mu)
    sigma[sigma == 0] = spread

    a, b = (lower - mu) / sigma, (upper - mu) / sigma
    samples = truncnorm.rvs(a, b, loc=mu, scale=sigma, size=(n, mu.size), random_state=seed)

    return samples, mu


def marginal_stats(idata, param_names=PARAM_NAMES):

    """
    Marginal percentiles (p16, p50, p84), bulk ESS and autocorrelation (tau = samples / ESS) of each parameter. The
    index is the parameter name or, for a double-population trace, the (pop, param) pair.
    """

    _require_mcmc(idata, 'marginal_stats', allowed=MCMC_TYPES)
    theta = posterior_thetas(idata, param_names)                                    # (chain, draw, pop, param)
    n_samples = theta.shape[0] * theta.shape[1]
    pct = np.percentile(theta.reshape(n_samples, -1), (16, 50, 84), axis=0)           # (3, pop * param)

    ess = az.ess(idata, var_names=list(param_names), method='bulk')
    ess = np.column_stack([np.atleast_1d(ess[name].values) for name in param_names]).ravel()   # pop * param

    pops = pop_names(idata)
    index = list(param_names) if len(pops) == 1 else pd.MultiIndex.from_product([pops, param_names],
                                                                                names=['pop', 'param'])

    return pd.DataFrame(np.column_stack([pct.T, ess, n_samples / ess]), index=index,
                        columns=['p16', 'p50', 'p84', 'ess', 'tau'])


def node_table(idata, uniform_node_prior=False, d=None):
    """
    Posterior mass of every visited (age, Z) grid node plus the conditional medians of E(B-V) and log(A)
    within it. The likelihood is constant inside each node's cell, so the chain is a discrete mixture.
    uniform_node_prior=True divides out the cell widths, i.e. every node gets the same prior weight instead of
    one proportional to its (age, log Z) cell area.
    """
    _require_mcmc(idata, 'node_table')
    d = SSPGrid.from_idata(idata) if d is None else d
    theta = flat_samples(idata)
    rows = d.rows(theta[:, 0], theta[:, 1])

    ok = rows >= 0
    if not ok.all():
        _logger.warning(f'{int((~ok).sum())} of the {rows.size} posterior samples fall on (age, Z) combinations '
                        f'missing from the grid. They are excluded from the node table.')

    df = pd.DataFrame({'row': rows[ok], 'ebv': theta[ok, 2], 'log_A': theta[ok, 3]})
    tab = df.groupby('row').agg(n=('ebv', 'size'), ebv_p50=('ebv', 'median'), log_A_p50=('log_A', 'median'))

    weight = tab['n'].to_numpy(dtype=float)
    if uniform_node_prior:
        (t_lo, t_hi), (z_lo, z_hi) = d.bounds[0], d.bounds[1]
        i_age = np.searchsorted(d.age_log, d.age_node[tab.index])  # exact matches: age_log = unique(age_node)
        i_z = np.searchsorted(d.z_log, d.z_node[tab.index])
        weight /= _cell_widths(d.age_log, t_lo, t_hi)[i_age] * _cell_widths(d.z_log, z_lo, z_hi)[i_z]

    tab['prob'] = weight / weight.sum()
    tab.insert(0, 'log_age', d.age_node[tab.index])
    tab.insert(1, 'Z', np.power(10, d.z_node[tab.index]))

    return tab.sort_values('prob', ascending=False)


def predictive_band(idata, n_draws=500, q=(16, 50, 84), seed=None, d=None):
    """Pointwise percentiles of the model spectra of random posterior draws (marginalizes over nodes). For two
    populations each draw's model is the sum of both, so the band is that of the total spectrum."""
    _require_mcmc(idata, 'predictive_band', allowed=MCMC_TYPES)
    d = SSPGrid.from_idata(idata) if d is None else d
    theta = posterior_thetas(idata)
    theta = theta.reshape(-1, *theta.shape[2:])                                      # (sample, pop, param)
    idx = np.random.default_rng(seed).choice(len(theta), size=min(n_draws, len(theta)), replace=False)
    models = np.array([m for m in (d.model_sum(t) for t in theta[idx]) if m is not None])
    return np.percentile(models, q, axis=0)


def best_fit(idata, uniform_node_prior=False, d=None):

    """
    Self-consistent optimum without interpolation: the (age, Z) node with the highest posterior mass and, for
    that same node, the E(B-V) and log(A) that maximize the likelihood (refine=True) or their conditional
    posterior medians (refine=False). Returns theta, the model spectrum and the node table.
    """

    d = SSPGrid.from_idata(idata) if d is None else d
    tab = node_table(idata, uniform_node_prior, d=d)
    row = int(tab.index[0])

    ebv, log_A = tab.iloc[0][['ebv_p50', 'log_A_p50']]

    theta = [float(d.age_node[row]), float(d.z_node[row]), float(ebv), float(log_A)]

    med = np.median(flat_samples(idata)[:, :2], axis=0)
    row_med = int(d.rows(med[0], med[1])[0])
    if row_med != row:
        p_med = float(tab['prob'].get(row_med, 0.0))
        _logger.warning(f'The marginal-median node (log(age)={med[0]:.2f}, log10(Z)={med[1]:.3f}) differs from '
                        f'the maximum-posterior node (log(age)={theta[0]:.2f}, log10(Z)={theta[1]:.3f}): '
                        f'P = {p_med:.3f} vs {tab["prob"].iloc[0]:.3f}.')

    return theta, d.model(theta), tab


def best_fit_double(idata, d=None, n_candidates=10, ebv_step=0.005):

    """
    Maximum-likelihood two-population fit: the sum of both populations that best reproduces the observed spectrum.
    The (pop1, pop2) node combinations of the posterior draws with the lowest chi2 (up to `n_candidates` distinct
    ones) are refined: E(B-V) of each population on a regular grid no coarser than `ebv_step` and the two amplitudes
    solved by bounded weighted least squares. Returns thetas (pop, param), the summed model and its chi2.
    """

    _require_mcmc(idata, 'best_fit_double', allowed=(ANALYSIS_TYPES['double'],))
    d = SSPGrid.from_idata(idata) if d is None else d
    theta = posterior_thetas(idata)
    theta = theta.reshape(-1, *theta.shape[2:])                                      # (sample, pop, param)

    chi2 = _chi2_samples(d, theta)
    ok = np.isfinite(chi2)
    if not ok.any():
        raise SpecSyError(f'None of the {chi2.size} posterior samples has a finite chi2: their (age, Z) nodes are '
                          f'missing from the grid.')

    # Node combinations of the lowest-chi2 draws, best first
    order = np.flatnonzero(ok)[np.argsort(chi2[ok], kind='stable')]
    rows = d.rows(theta[order, :, 0].ravel(), theta[order, :, 1].ravel()).reshape(-1, 2)
    _, first = np.unique(rows, axis=0, return_index=True)
    candidates = rows[np.sort(first)[:n_candidates]]

    # E(B-V) grid and amplitude limits of each population
    y, w = d.lum[d.mask], 1.0 / d.lum_err[d.mask] ** 2
    ebv_grids = [np.linspace(lo, hi, int(np.ceil((hi - lo) / ebv_step)) + 1) for lo, hi in d.bounds[:, 2]]
    trans = [d.red_corr[d.mask] ** grid[:, None] for grid in ebv_grids]
    amp1, amp2 = 10.0 ** d.bounds[:, 3]

    best_chi2, best = np.inf, None
    for r1, r2 in candidates:
        a1, a2, chi2_pair = _pair_chi2(trans[0] * d.grid_flux[r1, d.mask], trans[1] * d.grid_flux[r2, d.mask], y, w,
                                       amp1, amp2)
        chi2_pair = np.where(np.isfinite(chi2_pair), chi2_pair, np.inf)
        i, j = np.unravel_index(np.argmin(chi2_pair), chi2_pair.shape)
        if chi2_pair[i, j] < best_chi2:
            best_chi2 = float(chi2_pair[i, j])
            best = [[d.age_node[r1], d.z_node[r1], ebv_grids[0][i], np.log10(a1[i, j])],
                    [d.age_node[r2], d.z_node[r2], ebv_grids[1][j], np.log10(a2[i, j])]]

    if best is None:
        raise SpecSyError(f'None of the {len(candidates)} best node combinations has a finite chi2 after the E(B-V) '
                          f'and amplitude refinement.')

    thetas = np.array(best, dtype=float)
    return thetas, d.model_sum(thetas), best_chi2


def summary_ssp(trace, truth_dict=None, var_names=None, fname=None):

    """
    arviz summary of an MCMC trace with the p50, p16 and p84 percentiles and, for a simulation, the true values. The
    sampling configuration of the trace (see sampling_config) is stored in df.attrs. With `fname` the table is saved
    followed by that configuration as commented lines (see save_summary).
    """

    _require_mcmc(trace, 'summary_ssp', allowed=MCMC_TYPES)

    # arviz summary: one row per parameter ('log_age') or, for two populations, per parameter and population
    # ('log_age[pop1]')
    df = az.summary(trace, var_names=var_names)

    # Insert p50, p16, p84 as the 3rd, 4th and 5th columns
    post = trace.posterior

    def samples(label):
        name, _, pop = label.rstrip(']').partition('[')
        return (post[name].sel(pop=pop) if pop else post[name]).values

    for i, (col, q) in enumerate(zip(('p50', 'p16', 'p84'), (50, 16, 84)), start=2):
        df.insert(i, col, [np.percentile(samples(label), q) for label in df.index])

    # Insert the true values from a simulation: the argument takes precedence over those stored in the trace
    pops = pop_names(trace)
    outputs = getattr(trace, 'outputs', None)
    truth = None
    if truth_dict is not None:
        truth = truth_array(truth_dict, len(pops), _truth_offset(trace_log_mass_offset(trace)))
    elif (outputs is not None) and ('truth' in outputs):
        truth = outputs['truth'].values

    if truth is not None:
        labels = list(PARAM_NAMES) if len(pops) == 1 else [f'{name}[{pop}]' for pop in pops for name in PARAM_NAMES]
        truth_vals = dict(zip(labels, np.ravel(truth)))
        df.insert(5, 'true_values', [truth_vals[label] for label in df.index])

    # Sampling configuration and PyMC run attributes
    df.attrs.update(sampling_config(trace))
    if fname is not None:
        save_summary(df, fname)

    return df


def single_pop_model(grid):

    """PyMC model of one population: flat priors inside the grid bounds and the Gaussian likelihood of the nearest-node
    model (-inf where the node is missing from the grid)."""

    (t_lo, t_hi), (z_lo, z_hi), (e_lo, e_hi), (a_lo, a_hi) = grid.bounds
    lum, lum_err = grid.lum[grid.mask], grid.lum_err[grid.mask]
    log_norm = np.sum(np.log(2 * np.pi * lum_err ** 2))

    @wrap_py(itypes=[pt.dscalar] * 4, otypes=[pt.dscalar])
    def _loglike(log_age, log_met, ebv, log_amp):
        y_model = grid.model([float(log_age), float(log_met), float(ebv), float(log_amp)])
        if y_model is None:
            return np.asarray(-np.inf, dtype='float64')
        resid = (lum - y_model[grid.mask]) / lum_err
        return np.asarray(-0.5 * (resid @ resid + log_norm), dtype='float64')

    with pm.Model() as model:

        # Flat priors in the native parameter space (no interval transform): hard walls as in emcee
        log_age = pm.Uniform('log_age', t_lo, t_hi, default_transform=None)
        log_z = pm.Uniform('log_Z', z_lo, z_hi, default_transform=None)
        ebv = pm.Uniform('ebv', e_lo, e_hi, default_transform=None)
        log_amp = pm.Uniform('log_A', a_lo, a_hi, default_transform=None)

        pm.Potential('loglike', _loglike(log_age, log_z, ebv, log_amp))

    return model


def double_pop_model(grid, pair_allowed):

    """
    PyMC model of two populations: each parameter is a ('pop',) vector with the flat prior of each population's
    bounds (pop, param, limit). The likelihood compares the sum of both models with the observation and is -inf where
    the pair of nodes breaks the joint age-Z prior (`pair_allowed`).
    """

    lo, hi = grid.bounds[..., 0], grid.bounds[..., 1]                                # (pop, param)

    @wrap_py(itypes=[pt.dvector] * 4, otypes=[pt.dscalar])
    def _loglike(log_age, log_met, ebv, log_amp):
        thetas = np.column_stack([log_age, log_met, ebv, log_amp])                    # (pop, param)
        ll = log_likelihood_double(thetas, grid, pair_allowed)
        return np.asarray(ll, dtype='float64')

    with pm.Model(coords={'pop': list(POP_NAMES)}) as model:

        # Flat priors in the native parameter space (no interval transform): hard walls as in emcee
        log_age = pm.Uniform('log_age', lo[:, 0], hi[:, 0], dims='pop', default_transform=None)
        log_z = pm.Uniform('log_Z', lo[:, 1], hi[:, 1], dims='pop', default_transform=None)
        ebv = pm.Uniform('ebv', lo[:, 2], hi[:, 2], dims='pop', default_transform=None)
        log_amp = pm.Uniform('log_A', lo[:, 3], hi[:, 3], dims='pop', default_transform=None)

        pm.Potential('loglike', _loglike(log_age, log_z, ebv, log_amp))

    return model


def _chi2_samples(d, thetas, chunk=2000):
    """chi2 of every sample in `thetas` (sample, pop, param) with the sum of the nearest-node models of its
    populations (inf if a node is missing from the grid), in chunks of `chunk` samples."""

    y, err, flux, log_t = d.lum[d.mask], d.lum_err[d.mask], d.grid_flux[:, d.mask], np.log(d.red_corr[d.mask])
    rows = d.rows(thetas[..., 0].ravel(), thetas[..., 1].ravel()).reshape(thetas.shape[:2])

    chi2 = np.full(len(thetas), np.inf)
    ok = np.flatnonzero((rows >= 0).all(axis=1))
    for start in range(0, ok.size, chunk):
        idx = ok[start:start + chunk]
        scale = np.exp(np.log(10.0) * thetas[idx, :, 3, None] + thetas[idx, :, 2, None] * log_t)   # (sample, pop, pix)
        model = np.sum(scale * flux[rows[idx]], axis=1)
        chi2[idx] = np.sum(((y - model) / err) ** 2, axis=1)

    return chi2


def _mcmc_outputs(idata, d, band_draws=1000, seed=None, keep=None, attrs=None):

    """
    outputs group of an MCMC trace (one or two populations): best fit (theta and model spectrum, the sum of both
    populations for two), predictive band of the total spectrum and marginal stats, plus the node table for a single
    population. `keep` holds extra {name: (dims, values)} entries (p0, p0_arr, truth) and `attrs` extra attributes.
    """

    a_type = analysis_type(idata)
    double = a_type == ANALYSIS_TYPES['double']
    pops = pop_names(idata)
    dims = ('pop', 'param') if double else ('param',)
    shape = (len(pops), len(PARAM_NAMES)) if double else (len(PARAM_NAMES),)

    p16, p50, p84 = predictive_band(idata, n_draws=band_draws, seed=seed, d=d)
    stats = marginal_stats(idata)

    data = {**(keep or {}),
            'band_p16': ('pixel', p16), 'band_p50': ('pixel', p50), 'band_p84': ('pixel', p84),
            **{f'marginal_{col}': (dims, stats[col].to_numpy().reshape(shape)) for col in stats.columns}}

    fit_attrs = {}
    if double:
        theta, model, chi2 = best_fit_double(idata, d=d)
        data.update(theta=(dims, theta), best_model=('pixel', model))
        fit_attrs['best_chi2'] = chi2
    else:
        theta, model, tab = best_fit(idata, d=d)
        data.update(theta=(dims, np.asarray(theta, dtype=float)), best_model=('pixel', model),
                    node_log_age=('rank', tab['log_age'].to_numpy()), node_Z=('rank', tab['Z'].to_numpy()),
                    node_ebv_p50=('rank', tab['ebv_p50'].to_numpy()),
                    node_log_A_p50=('rank', tab['log_A_p50'].to_numpy()), node_prob=('rank', tab['prob'].to_numpy()))

    return xr.Dataset(data, coords={'param': list(PARAM_NAMES), **({'pop': pops} if double else {})},
                      attrs={'param_names': list(PARAM_NAMES), 'analysis_type': a_type, **(attrs or {}), **fit_attrs})


def update_fit_results(idata, band_draws=1000, seed=None):
    """Recomputes the outputs group (best fit, predictive band, marginal stats and, for one population, the node
    table) from the posterior, keeping p0, p0_arr, truth and the attributes."""

    _require_mcmc(idata, 'update_fit_results', allowed=MCMC_TYPES)
    old = idata.outputs
    keep = {key: (old[key].dims, old[key].values) for key in ('p0', 'p0_arr', 'truth') if key in old}
    idata['outputs'] = _mcmc_outputs(idata, SSPGrid.from_idata(idata), band_draws, seed, keep, attrs=dict(old.attrs))

    # The predictive band now comes from these draws
    if SAMPLING_GROUP in idata.children:
        idata[SAMPLING_GROUP].attrs['band_draws'] = encode_attr(band_draws)

    return idata


class StellarSynthesis:


    def __init__(self, spec, stellar_binaries, red_law='CCM89', r_v=None, distance=None, mass_ref=1e6):

        # Inputs
        self.spec = spec
        self.stellar_ssp = stellar_binaries

        # Physical scale of the amplitude, stored in the trace: distance [Mpc] and mass of the SSP models [Msun]
        self.distance = None if distance is None else float(distance)
        self.mass_ref = float(mass_ref)

        # Extinction
        self.red_law = red_law
        self.r_v = DEFAULT_RV.get(red_law, 3.1) if r_v is None else r_v

        # Model grid set by prepare_inputs: observation, extinction transmission, node fluxes (stellar + nebular) and
        # prior bounds. It is the only copy of these arrays
        self.grid = None
        self.p0 = None
        self.p0_arr = None

        # Initial-value search settings of prepare_inputs, stored in the trace with the sampling configuration
        self.ebv_step = None
        self.p0_bootstrap = None

        # Two populations: joint age-Z prior of their nodes
        self.order_overlap = None
        self.pair_allowed = None

        # Sampling
        self.analysis = None
        self.pm_model = None
        self.label_model = None
        self.idata = None

        return


    def security_checks(self, **params):

        # Unpack the spectrum
        wave_arr, flux_arr, err_arr, mask_arr = self.spec.retrieve.spectrum(return_arrays=True)
        mask_arr = ~mask_arr  # After inversion: True = pixel is used (not masked)

        # The likelihood needs the flux uncertainty
        if err_arr is None:
            raise SpecSyError('The input spectrum has no uncertainty array. The stellar synthesis fit needs the flux '
                              'uncertainty: please provide it when creating the spectrum.')

        # Selected SSP spectra: loaded and one per (age, Z) node
        subset = self.stellar_ssp.frame.loc[self.stellar_ssp._select(**params)]

        n_missing = int((~self.stellar_ssp._loaded_mask()[subset.index.to_numpy()]).sum())
        if n_missing > 0:
            raise SpecSyError(f'{n_missing} of the {len(subset)} selected spectra are not loaded. '
                              f'Please create the object with StellarBinaries.from_source(..., load_spectra=True).')

        dup_mask = subset.duplicated(['age', 'metallicity'], keep=False)
        if dup_mask.any():
            dups = subset.loc[dup_mask]
            varying = {col: dups[col].unique().tolist() for col in dups.columns
                       if (col not in ('age', 'metallicity', 'fpath')) and (dups[col].nunique(dropna=False) > 1)}
            raise SpecSyError(f'{int(dup_mask.sum())} of the {len(subset)} selected spectra share their age and '
                              f'metallicity with another one, so the grid nodes are not unique. They differ in: '
                              f'{varying if varying else "none (duplicated rows)"}. Please select one spectrum '
                              f'per node with the SSP selection arguments (e.g. library="...").')

        # Check SSP wavelength uniformity
        if not self.stellar_ssp.uniform_dispersion:
            raise SpecSyError(f'The input SSP data set does not have a unique wavelength array')

        # Check the unmasked pixels: finite wavelength, flux and error
        nonfinite = {name: mask_arr & ~np.isfinite(arr) for name, arr in (('Wavelength', wave_arr), ('Flux', flux_arr), ('Uncertainty', err_arr))}

        # Check the unmasked pixels: non-negative uncertainty (NaN compares False, so only real negatives are flagged)
        neg_err = mask_arr & (err_arr < 0)

        # Plot the problematic pixels before raising the errors
        if any(bad.any() for bad in nonfinite.values()) or neg_err.any():
            from specsy.plotting.pSSP import plot_bad_pixels
            plot_bad_pixels(wave_arr, flux_arr, err_arr, mask_arr, nonfinite, neg_err)

        for name, bad in nonfinite.items():
            if bad.any():
                raise SpecSyError(f'The input {name.lower()} array has {bad.sum()} non-finite (NaN/inf) unmasked '
                                  f'pixels, first at index {np.flatnonzero(bad)[0]}')

        if neg_err.any():
            raise SpecSyError(f'The input uncertainty array has {neg_err.sum()} negative unmasked pixels, '
                              f'first at index {np.flatnonzero(neg_err)[0]}')

        # Unmasked pixels with zero uncertainty: excluded from the fit (their 1/err^2 weight is infinite)
        zero_err = mask_arr & (err_arr == 0)
        if zero_err.any():
            _logger.warning(f'The input uncertainty array has {zero_err.sum()} unmasked pixels with zero value '
                            f'(first at index {np.flatnonzero(zero_err)[0]}, {wave_arr[zero_err][0]:.2f} Å). '
                            f'They are excluded from the fit.')
            mask_arr = mask_arr & ~zero_err

        # Check SSP wavelength matches observation
        ssp_wave = self.stellar_ssp.wave_series.at[0]
        if ssp_wave.size != wave_arr.size:
            raise SpecSyError(f'The SSP wavelength array has {ssp_wave.size} pixels but the observation has '
                              f'{wave_arr.size}. Please resample the SSPs with to_stellar_binaries(disp_intvl=...).')
        if not np.allclose(ssp_wave, wave_arr):
            raise SpecSyError(f'The input SSP wavelength array does not match the observation wavelength array')

        return wave_arr, flux_arr, err_arr, mask_arr


    def _build_grid(self, wave_arr, flux_arr, err_arr, mask_arr, model=None, prior_bounds=None, add_nebular=False,
                    ion_frame=None, gamma_table=None, neb_grid=None, **params):

        """
        Model grid shared by prepare_inputs (one or two populations) and fit_age_Z_grid: the (age, Z) nodes selected
        with `params`, their stellar (+ nebular) fluxes, the observation, the extinction transmission and the prior
        bounds ((4, 2), or (pop, 4, 2) for two populations sharing the grid). Returns the SSPGrid and the model label.
        It does not modify the object, so a diagnostic like fit_age_Z_grid cannot alter the prepare_inputs setup.
        """

        # Check model
        label_model = 'single_population_nearest' if model is None else model

        # Prepare the inputs for the model
        match label_model:

            case 'single_population_nearest' | 'double_population_nearest':
                subset = self.stellar_ssp.frame.loc[self.stellar_ssp._select(**params)]
                pairs = subset[['age', 'metallicity']].sort_values(['metallicity', 'age'])

                age_node = pairs['age'].to_numpy(dtype=float)
                z_node = np.log10(pairs['metallicity'].to_numpy(dtype=float))

                # Grid axes (the SSPGrid builds the flux row of each (metallicity, age) node from them)
                age_log, z_log = np.unique(age_node), np.unique(z_node)

                # Compute the Theoretical fluxes for the model
                grid_flux = np.stack(self.stellar_ssp.flux_series.loc[pairs.index].to_numpy())

                # Nebular continuum: fixed per node (set by its Q), so it is added to the grid once
                grid_neb = None
                if add_nebular:
                    if neb_grid is None:
                        if ion_frame is None:
                            raise SpecSyError('add_nebular=True requires ion_table (from load_ionization_table) '
                                              'or a precomputed neb_grid')
                        if isinstance(ion_frame, (str, bytes)) or hasattr(ion_frame, '__fspath__'):
                            ion_frame = load_ionization_frame(ion_frame)
                        log_q = ion_table_log_q(ion_frame, age_node, z_node)
                        gamma_table = (NEB_GAMMA_WAVE, NEB_GAMMA_COEF) if gamma_table is None else gamma_table
                        neb_grid = nebular_continuum(wave_arr, log_q, *gamma_table)

                    grid_neb = np.asarray(neb_grid, dtype=float)
                    if grid_neb.shape != grid_flux.shape:
                        raise SpecSyError(f'Nebular grid shape {grid_neb.shape} does not match the SSP grid '
                                          f'{grid_flux.shape}')
                    grid_flux = grid_flux + grid_neb

                # Get the extinciton curve
                red_corr = np.power(10.0, -0.4 * extinction_curve(wave_arr, self.red_law, self.r_v))

                # Unpack the model priors: (4, 2) or, already parsed by _double_bounds, (pop, 4, 2). A missing log(A)
                # row comes from the mass limits (physical units) or from the configuration
                if prior_bounds is None:
                    bounds = self._default_bounds()
                elif isinstance(prior_bounds, np.ndarray) and (prior_bounds.ndim == 3):
                    bounds = prior_bounds.astype(float)
                else:
                    bounds = bounds_array(prior_bounds)
                bounds = self._fill_amplitude_bounds(bounds)

                # Full-grid container used by the model evaluation (observation and fitted pixels included)
                grid = SSPGrid(wave=wave_arr, lum=flux_arr, lum_err=err_arr, mask=mask_arr, red_corr=red_corr,
                               grid_flux=grid_flux, age_node=age_node, z_node=z_node, age_log=age_log, z_log=z_log,
                               bounds=bounds, grid_neb=grid_neb, red_law=self.red_law, r_v=self.r_v)

            case _ :
                raise SpecSyError(f'SSP synthesis model "{model}" is not recognized')

        return grid, label_model


    def prepare_inputs(self, model=None, prior_bounds=None, initial_values=None, add_nebular=False, ion_frame=None,
                       gamma_table=None, neb_grid=None, p0_bootstrap=None, plot_results=False, rng_seed=None,
                       double_population=False, order_overlap=True, ebv_step=None, **params):

        """
        Model grid, observation, extinction, prior bounds, initial values and PyMC model of a single-population
        (analysis_type="population_synthesis") or, with double_population=True, a two-population
        (analysis_type="double_pop_model") fit.

        With two populations each one has its own age, metallicity, E(B-V) and amplitude and, with add_nebular=True,
        its own nebular continuum (set by its Q). The sum of both, each reddened with its E(B-V) and the same extinction
        law, is compared with the observation. Both populations use the same grid selection (**params).

        prior_bounds      : (4, 2) prior limits in PARAM_NAMES order (default: the configuration bounds of the SSP
                            source). With two populations, {'pop1': (4, 2), 'pop2': (4, 2)} or a single (4, 2) array
                            shared by both. The log_A row can be left out (3 rows, None or [nan, nan]): if the
                            amplitude converts into a mass (luminosity units, or a flux density with a distance) its
                            limits are log10(M/Msun) = LOG_MASS_BOUNDS (configuration log_mass_bounds),
                            otherwise those of the configuration. With prior_bounds=None the same applies to the
                            configuration log_A row.
        initial_values    : [log_age, log_Z, ebv, log_A] or, with two populations, {'pop1': [...], 'pop2': [...]}. By
                            default they come from an exhaustive chi2 search (get_initial_values or
                            get_initial_values_double) with E(B-V) every `ebv_step` and the amplitudes solved by
                            (bounded) least squares.
        p0_bootstrap      : single population only. True (500) or the number of noise realizations of the observed
                            flux whose exhaustive-search solutions are averaged (nanmean) into p0 (0: a single fit).
        double_population : fit two populations instead of one.
        order_overlap     : two populations only. Joint age-Z prior: they never sit on the same grid node and, with True,
                            on the nodes both prior boxes reach pop1 takes the younger one (or the lower Z at the same
                            age), so the two labels cannot swap there. With False only the shared node is excluded.
        ebv_step          : E(B-V) step of the initial-value search.

        ebv_step and p0_bootstrap default to the [stellar.continuum.stellar_synthesis.single_population.initial_values]
        or [...double_population.initial_values] configuration.
        """

        # Unpack the spectrum data Check the object spectrum and SSP match
        wave_arr, flux_arr, err_arr, mask_arr = self.security_checks(**params)

        # A previous model is not valid anymore: sample() needs a complete prepare_inputs
        self.pm_model = None

        # Initial-value search settings: the configuration defaults updated with the arguments
        self.analysis = ANALYSIS_TYPES['double' if double_population else 'single']
        p0_cfg = config_section(self.analysis, 'initial_values', ebv_step=ebv_step, p0_bootstrap=p0_bootstrap)
        ebv_step, p0_bootstrap = float(p0_cfg['ebv_step']), p0_cfg['p0_bootstrap']
        self.ebv_step, self.p0_bootstrap = ebv_step, 0

        # Load bounds single population
        if not double_population:
            dict_args = [name for name, arg in (('prior_bounds', prior_bounds), ('initial_values', initial_values))
                         if isinstance(arg, dict)]
            if dict_args:
                raise SpecSyError(f'The {dict_args} are given per population: use double_population=True for a '
                                  f'two-population fit.')

        # Load bounds double population
        else:
            model = 'double_population_nearest'
            prior_bounds = self._double_bounds(prior_bounds)

        # Model grid, observation, extinction and prior bounds
        self.grid, self.label_model = self._build_grid(wave_arr, flux_arr, err_arr, mask_arr, model, prior_bounds,
                                                       add_nebular, ion_frame, gamma_table, neb_grid, **params)

        # Infer initial values if not provided
        if not double_population:
            self.order_overlap, self.pair_allowed = None, None
            self._single_p0(initial_values, flux_arr, err_arr, p0_bootstrap, ebv_step, rng_seed)
            self.pm_model = single_pop_model(self.grid)

        else:
            if p0_bootstrap:
                _logger.warning(f'The p0 bootstrap (p0_bootstrap={p0_bootstrap}) is only available for a single '
                                f'population: it is skipped.')
            self.order_overlap = bool(order_overlap)
            self.pair_allowed = partial(_pair_allowed, **_pair_rule(self.grid, self.grid.bounds, self.order_overlap))
            self._double_p0(initial_values, ebv_step)
            self.pm_model = double_pop_model(self.grid, self.pair_allowed)

        # Plot initial pre-launch diagnostic
        if plot_results:
            plot_prepare_diagnostic(self.stellar_ssp, self.grid.bounds, self.p0, self.p0_arr,
                                    libraries=params.get('library'), user_p0=initial_values is not None,
                                    m_offset=self._log_mass_offset())

        return


    def _double_bounds(self, prior_bounds):

        """Prior bounds of the two populations as a (pop, param, limit) array from a {'pop1': (4, 2), 'pop2': (4, 2)}
        dict or a single (4, 2) array shared by both (default: the configuration bounds of the SSP source). A missing
        log(A) row (see bounds_array) is left as NaN and completed in _build_grid."""

        if prior_bounds is None:
            return np.stack([self._default_bounds() for _ in POP_NAMES])

        if not isinstance(prior_bounds, dict):
            prior_bounds = {pop: prior_bounds for pop in POP_NAMES}

        missing = [pop for pop in POP_NAMES if pop not in prior_bounds]
        if missing:
            raise SpecSyError(f'The prior_bounds are missing the populations {missing}. Expected keys: {list(POP_NAMES)}')

        return np.stack([bounds_array(prior_bounds[pop]) for pop in POP_NAMES])


    def _default_bounds(self):
        """Configuration bounds of the SSP source with the log(A) row left out (NaN), so that _fill_amplitude_bounds
        takes it from the mass limits when the amplitude has physical units."""
        bounds = bounds_array(specsy_cfg['stellar']['ssp'][self.stellar_ssp.source]['bounds'])
        bounds[3] = np.nan
        return bounds


    def _fill_amplitude_bounds(self, bounds):

        """
        Completes the missing (NaN) log(A) rows of `bounds` ((4, 2) or (pop, 4, 2)). If the amplitude converts into a
        stellar mass (luminosity units, or a flux density with a distance), they are log10(M/Msun) =
        LOG_MASS_BOUNDS (configuration log_mass_bounds) minus the mass offset; otherwise the
        log(A) bounds of the configuration.
        """

        missing = np.isnan(bounds[..., 3, :]).all(axis=-1)                              # () or (pop,)
        if not missing.any():
            return bounds

        offset = self._log_mass_offset()
        if offset is not None:
            log_mass = np.asarray(LOG_MASS_BOUNDS, dtype=float)
            amp_bounds = log_mass - offset
            label = f'log10(M/Msun) = {log_mass[0]:g} to {log_mass[1]:g}'
        else:
            amp_bounds = bounds_array(specsy_cfg['stellar']['ssp'][self.stellar_ssp.source]['bounds'])[3]
            if np.isnan(amp_bounds).any():
                raise SpecSyError(f'No log_A prior bounds: they are not given and the amplitude cannot be converted '
                                  f'into a mass for the "{self.spec.units_flux}" flux units without a distance, while '
                                  f'the "{self.stellar_ssp.source}" configuration bounds do not include them.')
            label = 'configuration'

        bounds = bounds.copy()
        bounds[..., 3, :] = np.where(missing[..., None], amp_bounds, bounds[..., 3, :])
        print(f'- log(A) bounds ({label}): {amp_bounds[0]:0.3f} to {amp_bounds[1]:0.3f}')

        return bounds


    def _single_p0(self, initial_values, flux_arr, err_arr, p0_bootstrap, ebv_step, rng_seed):

        """Initial values of one population: the user values, a single exhaustive fit to the observed flux or the
        nanmean of a bootstrap of them."""

        n_boot = 500 if p0_bootstrap is True else int(p0_bootstrap or 0)
        self.p0_arr = None
        if initial_values is not None:
            if n_boot > 0:
                _logger.warning(f'Initial values were provided: the p0 bootstrap ({n_boot} realizations) '
                                f'is skipped.')
            self.p0 = np.asarray(initial_values, dtype=float)

            # Initial values outside the prior bounds (the sampler would start at zero probability)
            outside = np.flatnonzero((self.p0 < self.grid.bounds[:, 0]) | (self.p0 > self.grid.bounds[:, 1]))
            if outside.size:
                _logger.warning('The initial values are outside the prior bounds for: '
                                + ', '.join(f'{PARAM_NAMES[i]}={self.p0[i]:.4f} (bounds: '
                                            f'{self.grid.bounds[i, 0]:.4f} to {self.grid.bounds[i, 1]:.4f})'
                                            for i in outside))

        elif n_boot > 0:
            self.p0_bootstrap = n_boot
            flux_in, err_in = np.asarray(flux_arr, dtype=float), np.asarray(err_arr, dtype=float)
            noise = np.random.default_rng(rng_seed).standard_normal((n_boot, flux_in.size))
            self.p0_arr = get_initial_values(flux_in + err_in * noise, err_in, self.grid.mask, self.grid,
                                             self.grid.bounds, ebv_step=ebv_step)
            self.p0 = np.nanmean(self.p0_arr, axis=0)
        else:
            self.p0 = get_initial_values(flux_arr, err_arr, self.grid.mask, self.grid, self.grid.bounds,
                                         ebv_step=ebv_step, show_solution=False)

        p0_label = '' if self.p0_arr is None else f' (nanmean of {len(self.p0_arr)} bootstrap fits)'
        print(f'- p0 values{p0_label}: log(age) = {self.p0[0]:0.4f}, '
                            f'Z = {np.power(10, self.p0[1]):0.5f}, '
                            f'E(B-V) = {self.p0[2]:0.3f}, '
                            f'log(A) = {self.p0[3]:0.4f}')

        return


    def _double_p0(self, initial_values, ebv_step):

        """Initial values (pop, param) of two populations: the user values or an exhaustive search over every pair of
        nodes allowed by the joint age-Z prior."""

        self.p0_arr = None
        if initial_values is not None:
            if not isinstance(initial_values, dict):
                raise SpecSyError(f'With double_population=True the initial_values are a dict with one '
                                  f'[log_age, log_Z, ebv, log_A] per population. Expected keys: {list(POP_NAMES)}')
            missing = [pop for pop in POP_NAMES if pop not in initial_values]
            if missing:
                raise SpecSyError(f'The initial_values are missing the populations {missing}. '
                                  f'Expected keys: {list(POP_NAMES)}')
            self.p0 = np.stack([np.asarray(initial_values[pop], dtype=float) for pop in POP_NAMES])

            # Initial values outside the prior bounds or breaking the joint prior (the walkers start around them)
            outside = [f'{pop} {name}={self.p0[k, i]:.4f} (bounds: {self.grid.bounds[k, i, 0]:.4f} to '
                       f'{self.grid.bounds[k, i, 1]:.4f})' for k, pop in enumerate(POP_NAMES)
                       for i, name in enumerate(PARAM_NAMES)
                       if not self.grid.bounds[k, i, 0] <= self.p0[k, i] <= self.grid.bounds[k, i, 1]]
            if outside:
                _logger.warning('The initial values are outside the prior bounds for: ' + ', '.join(outside))
            if not np.isfinite(log_likelihood_double(self.p0, self.grid, self.pair_allowed)):
                _logger.warning('The initial values put the populations on grid nodes that are missing or break '
                                'the joint age-Z prior (a shared node or, where the prior boxes overlap, pop2 '
                                'younger than pop1).')
        else:
            self.p0, chi2_p0 = get_initial_values_double(self.grid, self.pair_allowed, ebv_step)
            n_dof = int(self.grid.mask.sum()) - self.p0.size
            print(f'- p0 search: reduced chi2 = {chi2_p0 / n_dof:0.2f} ({n_dof} dof)')

        for k, pop in enumerate(POP_NAMES):
            print(f'- p0 values {pop}: log(age) = {self.p0[k, 0]:0.4f}, '
                  f'Z = {np.power(10, self.p0[k, 1]):0.5f}, '
                  f'E(B-V) = {self.p0[k, 2]:0.3f}, '
                  f'log(A) = {self.p0[k, 3]:0.4f}')

        return


    def fit_age_Z_grid(self, line_band, model=None, prior_bounds=None, add_nebular=False, ion_frame=None,
                       gamma_table=None, neb_grid=None, ebv_step=0.005, weighting='pixel', truth_dict=None,
                       plot_results=False, **params):

        """
        chi2 of every (age, Z) grid node inside the prior bounds on up to 4 line bands fitted simultaneously. The age
        and metallicity are fixed at each node, while E(B-V) (on a regular grid no coarser than `ebv_step`) and the
        amplitude (solved analytically and clipped to its bounds) are free and shared by all the bands, as in
        get_initial_values. Only the unmasked pixels inside the [w3, w4] intervals of the first 4 rows of `line_band`
        (a bands frame, as the residual_df of ssp_fitting_infograph) are fitted.

        weighting : 'pixel' (default) for the plain chi2 on the union of the band pixels (pixels shared by
                    overlapping bands count once), so wider bands weigh more. 'band' for the same total weight per
                    band: chi2 = N / n_bands * sum_b chi2_b / N_b, with N_b the pixels of band b and N those of their
                    union (equal to the plain chi2 for bands of the same width).

        Returns a trace (xarray DataTree, as arviz 1.x) for ssp_fitting_infograph with analysis_type="age_Z_grid_chi2" in the outputs
        attributes, one posterior draw per node (a single chain) sorted by increasing chi2, and the chi2 and reduced
        chi2 of each draw in the sample_stats group. The optimum is the first draw. The other arguments behave as in
        prepare_inputs. It is a stand-alone diagnostic: it does not modify the object (the prepare_inputs setup and
        the sampling trace are untouched), so the returned trace is not stored.
        """

        # Unpack the spectrum and build the model grid (local: the object is not modified)
        wave_arr, flux_arr, err_arr, mask_arr = self.security_checks(**params)
        grid, label_model = self._build_grid(wave_arr, flux_arr, err_arr, mask_arr, model, prior_bounds, add_nebular,
                                             ion_frame, gamma_table, neb_grid, **params)

        # Line bands: up to the first GRID_MAX_BANDS rows of the frame, fitted together
        if weighting not in GRID_WEIGHTINGS:
            raise SpecSyError(f'The weighting "{weighting}" is not recognized. Available: {GRID_WEIGHTINGS}')
        if len(line_band) > GRID_MAX_BANDS:
            _logger.info(f'The line_band frame has {len(line_band)} rows: only the first {GRID_MAX_BANDS} '
                         f'({", ".join(map(str, line_band.index[:GRID_MAX_BANDS]))}) are fitted.')
        bands = line_band.iloc[:GRID_MAX_BANDS]
        band_names = np.array([str(name) for name in bands.index])
        w3, w4 = bands['w3'].to_numpy(float), bands['w4'].to_numpy(float)

        # Unmasked pixels of each band (bands without any are dropped)
        in_band = grid.mask & (grid.wave >= w3[:, None]) & (grid.wave <= w4[:, None])
        n_pix_band = in_band.sum(axis=1)
        empty = n_pix_band == 0
        if empty.all():
            raise SpecSyError(f'None of the bands ({", ".join(band_names)}) has unmasked pixels in the '
                              f'{grid.wave[0]:.1f}-{grid.wave[-1]:.1f} Å spectrum.')
        if empty.any():
            _logger.warning(f'The bands ({", ".join(band_names[empty])}) have no unmasked pixels in the '
                            f'{grid.wave[0]:.1f}-{grid.wave[-1]:.1f} Å spectrum. They are not fitted.')
            in_band, n_pix_band, band_names, w3, w4 = (in_band[~empty], n_pix_band[~empty], band_names[~empty],
                                                      w3[~empty], w4[~empty])

        # Fitted pixels: union of the bands
        fit_mask = in_band.any(axis=0)
        n_pix, n_free, n_band = int(fit_mask.sum()), len(GRID_FREE_PARAMS), band_names.size
        band_label = ' + '.join(band_names)
        if n_pix <= n_free:
            raise SpecSyError(f'The {band_label} bands have {n_pix} unmasked pixels: at least {n_free + 1} are '
                              f'needed to fit {GRID_FREE_PARAMS}.')
        if (in_band.sum(axis=0) > 1).any():
            _logger.info(f'Some of the {band_label} bands overlap: their shared pixels count '
                         + ('once.' if weighting == 'pixel' else 'in each band.'))

        # Pixel weights of the chi2 (0 outside the bands): 1, or the same total weight N / n_bands for each band
        if weighting == 'pixel':
            fit_weight = fit_mask.astype(float)
        else:
            fit_weight = n_pix / n_band * np.sum(in_band / n_pix_band[:, None], axis=0)

        # chi2 of every (E(B-V), node) pair and, for each node, the E(B-V) and amplitude with the lowest one
        a_lo, a_hi = grid.bounds[3]
        idcs_box, ebv_grid, flux, w, w_trans, s_mm = _chi2_search_space(grid.lum_err, fit_mask, grid, grid.bounds,
                                                                        ebv_step, pix_weight=fit_weight)
        amp, chi2 = _chi2_amp(grid.lum[fit_mask], w, w_trans, flux, s_mm, a_lo, a_hi)
        chi2 = np.where(np.isfinite(chi2), chi2, np.inf)

        i_ebv, i_node = np.argmin(chi2, axis=0), np.arange(idcs_box.size)
        chi2_node, amp_node, ebv_node = chi2[i_ebv, i_node], amp[i_ebv, i_node], ebv_grid[i_ebv]

        # Nodes without a finite chi2
        ok = np.isfinite(chi2_node)
        if not ok.any():
            raise SpecSyError(f'None of the {ok.size} grid nodes has a finite chi2 in the {band_label} bands.')
        if not ok.all():
            _logger.warning(f'{int((~ok).sum())} of the {ok.size} grid nodes have a non-finite chi2 in the '
                            f'{band_label} bands (non-finite or null flux). They are excluded.')

        # Amplitudes clipped to the log(A) bounds: the chi2 of those nodes is not their minimum
        clipped = ok & (np.isclose(amp_node, 10.0 ** a_lo) | np.isclose(amp_node, 10.0 ** a_hi))
        if clipped.any():
            _logger.warning(f'{int(clipped.sum())} of the {int(ok.sum())} grid nodes have their amplitude clipped to '
                            f'the log(A) bounds ({a_lo}, {a_hi}). Consider widening them.')

        # One draw per node sorted by increasing chi2: the first one is the optimum
        order = np.flatnonzero(ok)[np.argsort(chi2_node[ok], kind='stable')]
        rows = idcs_box[order]
        theta = np.column_stack([grid.age_node[rows], grid.z_node[rows], ebv_node[order], np.log10(amp_node[order])])
        chi2_node, n_dof = chi2_node[order], n_pix - n_free

        coords = {'chain': [0], 'draw': np.arange(rows.size)}
        posterior = xr.Dataset({name: (('chain', 'draw'), theta[None, :, i]) for i, name in enumerate(PARAM_NAMES)},
                               coords=coords)
        sample_stats = xr.Dataset({'chi2': (('chain', 'draw'), chi2_node[None, :]),
                                   'chi2_red': (('chain', 'draw'), chi2_node[None, :] / n_dof)}, coords=coords)

        # Inputs with the fluxes of the fitted nodes (in the draw order) and outputs with the optimum and the bands
        outputs = xr.Dataset(
            {'theta': ('param', theta[0]),
             **({'truth': ('param', truth_array(truth_dict, 1, self._truth_log_offset()))}
                if truth_dict is not None else {}),
             'best_model': ('pixel', grid.model(theta[0])),
             'fit_weight': ('pixel', fit_weight),
             'band_name': ('band', band_names), 'band_w3': ('band', w3), 'band_w4': ('band', w4),
             'n_pix_band': ('band', n_pix_band)},
            coords={'param': list(PARAM_NAMES)},
            attrs={'param_names': list(PARAM_NAMES), 'model': label_model, 'analysis_type': ANALYSIS_TYPES['grid'],
                   'weighting': weighting, 'n_pix_fit': n_pix, 'n_free_params': n_free,
                   'ebv_step': float(ebv_step)})
        idata = xr.DataTree.from_dict({'posterior': posterior, 'sample_stats': sample_stats,
                                       'inputs': self._inputs_dataset(grid, rows), 'outputs': outputs})

        print(f'- Best node in {band_label} ({n_pix} pixels, {weighting} weighting, {rows.size} nodes): log(age) = {theta[0, 0]:0.4f}, '
              f'Z = {np.power(10, theta[0, 1]):0.5f}, E(B-V) = {theta[0, 2]:0.3f}, log(A) = {theta[0, 3]:0.4f}, '
              f'reduced chi2 = {chi2_node[0] / n_dof:0.2f}')

        # Age-metallicity coverage with the prior bounds and the best node
        if plot_results:
            plot_prepare_diagnostic(self.stellar_ssp, grid.bounds, theta[0], libraries=params.get('library'),
                                    m_offset=self._log_mass_offset(), p0_label=r'Best grid node ($\chi^2$)')

        return idata


    def sample(self, cfg=None, sampler=None, n_walkers=None, draws=None, tune=None, cores=None, spread=None,
               step_scale=None, step_kwargs=None, band_draws=None, rng_seed=None, truth_dict=None, **sample_kwargs):

        """
        MCMC sampling of the prepare_inputs model. The configuration (see SamplerConfig) is the
        [stellar.continuum.stellar_synthesis.single_population.sampling] or [...double_population.sampling] section,
        updated with the `cfg` dict (e.g. a run section of a TOML file) and then with the arguments that are not None.
        The step_kwargs and the extra keyword arguments (sample_kwargs, passed to pm.sample) are merged key by key.
        """

        if self.pm_model is None:
            raise SpecSyError('There is no model to sample: please run prepare_inputs(...) first.')

        # Sampling configuration: defaults < cfg < arguments
        config = SamplerConfig.from_cfg(self.analysis, cfg, sampler=sampler, n_walkers=n_walkers, draws=draws,
                                        tune=tune, cores=cores, spread=spread, step_scale=step_scale,
                                        step_kwargs=step_kwargs, band_draws=band_draws, rng_seed=rng_seed,
                                        sample_kwargs=sample_kwargs or None)

        # Initial walkers around p0 on grid nodes (for two populations, allowed by the joint age-Z prior)
        initvals, p0_walkers = self._initial_walkers(config.n_walkers, config.spread, config.rng_seed)

        with self.pm_model:

            # Step method with its proposal scale from the shifted p0
            step = build_step(self.pm_model, config, p0_walkers)

            # Wall time of the sampling (tuning and draws), in minutes
            start = perf_counter()
            self.idata = pm.sample(draws=config.draws, tune=config.tune, chains=config.n_walkers, cores=config.cores,
                                   initvals=initvals, random_seed=config.rng_seed, step=step, **config.sample_kwargs)
            sampling_time_min = round((perf_counter() - start) / 60, 3)

        # Sampling configuration stored in the trace, with the initial-value search settings of prepare_inputs
        sampling_cfg = {**asdict(config), 'ebv_step': self.ebv_step, 'p0_bootstrap': self.p0_bootstrap,
                        'sampling_time_min': sampling_time_min}

        # Add the inputs to the trace for future reconstruction
        self._parse_results(PARAM_NAMES, config.band_draws, config.rng_seed, truth_dict)

        # Sampling configuration (netCDF-safe attributes, so the in-memory and saved traces match)
        self.idata[SAMPLING_GROUP] = xr.Dataset(attrs={key: encode_attr(value) for key, value in sampling_cfg.items()})

        return self.idata


    def summary(self, truth_dict=None, var_names=None, verbose=True, fname=None):

        # Get the results table (saved with the sampling configuration if fname is given)
        results_df = summary_ssp(self.idata, truth_dict, var_names=var_names, fname=fname)

        # Print the true results versus output (one block per population)
        if verbose and (truth_dict is not None):
            pops = pop_names(self.idata)
            p0 = np.atleast_2d(self.p0)
            for k, pop in enumerate(pops):
                labels = list(PARAM_NAMES) if len(pops) == 1 else [f'{name}[{pop}]' for name in PARAM_NAMES]
                tag = '' if len(pops) == 1 else f' ({pop})'
                for title, values in ((f'True values{tag}', results_df.loc[labels, 'true_values'].to_numpy()),
                                      (f'Initial values{tag}', p0[k]),
                                      (f'Fitted values{tag}', results_df.loc[labels, 'p50'].to_numpy())):
                    print(f' - {title}: log(age) = {values[0]:0.3f}, log10(Z) = {values[1]:0.5f}, '
                          f'E(B-V) = {values[2]:0.3f}, log(A) = {values[3]:0.5f}')

        return results_df


    def _initial_walkers(self, n_walkers, spread, seed, oversample=10):

        """
        Initial walkers of one or two populations: truncated normals around the p0 of each population (see
        sample_truncnorm), keeping the first `n_walkers` whose (age, Z) nodes are in the grid and, for two populations,
        allowed by the joint age-Z prior. Returns the PyMC initvals and the shifted p0 (pop, param) of the step scale.
        """

        # One population is the pop = 1 case: p0 (pop, param) and bounds (pop, param, limit)
        double = self.analysis == ANALYSIS_TYPES['double']
        p0 = np.atleast_2d(self.p0)
        bounds = self.grid.bounds if double else self.grid.bounds[None]

        # Candidate walkers of each population, oversampled to replace those on invalid nodes
        rng = np.random.default_rng(seed)
        draws, mus = [], []
        for k, pop in enumerate(POP_NAMES[:len(p0)]):
            walkers, mu = sample_truncnorm(mu=p0[k], lower=bounds[k, :, 0], upper=bounds[k, :, 1],
                                           n=n_walkers * oversample,
                                           stellar_binaries=self.stellar_ssp, spread=spread, seed=rng,
                                           label=f' of {pop}' if double else '')
            draws.append(walkers)
            mus.append(mu)
        thetas = np.stack(draws, axis=1)                                                 # (walker, pop, param)

        # Valid walkers: every population on a grid node and, for two, a pair allowed by the joint age-Z prior
        rows = self.grid.rows(thetas[..., 0].ravel(), thetas[..., 1].ravel()).reshape(thetas.shape[:2])
        valid = (rows >= 0).all(axis=1)
        if double:
            valid &= self.pair_allowed(rows[:, 0], rows[:, 1])
        ok = np.flatnonzero(valid)

        rule = ' allowed by the joint age-Z prior (no shared node, pop1 younger where the prior boxes overlap)' \
            if double else ''
        if ok.size < n_walkers:
            raise SpecSyError(f'Only {ok.size} of the {len(thetas)} walkers drawn around p0 are on grid nodes{rule}; '
                              f'{n_walkers} are needed. Please check the initial values or increase the spread.')
        if ok.size < len(thetas):
            _logger.info(f'{len(thetas) - ok.size} of the {len(thetas)} candidate walkers are not on grid nodes{rule}. '
                         f'They are discarded.')

        # PyMC initial values: scalars for one population, (pop,) vectors for two
        thetas = thetas[ok[:n_walkers]]
        initvals = [{name: thetas[w, :, i].copy() if double else float(thetas[w, 0, i])
                     for i, name in enumerate(PARAM_NAMES)} for w in range(n_walkers)]

        return initvals, np.stack(mus)


    def _parse_results(self, param_names, band_draws, random_seed, truth_dict=None):

        # Nearest grid node of every population of every sample (ties go to the upper node); -1 marks (age, Z) cells
        # missing in the grid
        theta = posterior_thetas(self.idata, param_names)
        flat = theta.reshape(-1, len(param_names))
        rows = self.grid.rows(flat[:, 0], flat[:, 1])

        # Inputs: observation, extinction, bounds, full axes and only the grid nodes visited by the posterior
        self.idata['inputs'] = self._inputs_dataset(self.grid, np.unique(rows[rows >= 0]))

        # Initial values and truth (with a pop dimension for two populations)
        double = self.analysis == ANALYSIS_TYPES['double']
        dims = ('pop', 'param') if double else ('param',)
        keep = {}
        if self.p0 is not None:
            keep['p0'] = (dims, np.asarray(self.p0, dtype=float))
        if self.p0_arr is not None:
            keep['p0_arr'] = (('p0_draw', 'param'), np.asarray(self.p0_arr, dtype=float))
        if truth_dict is not None:
            keep['truth'] = (dims, truth_array(truth_dict, len(POP_NAMES) if double else 1, self._truth_log_offset()))

        # Best fit, predictive band, marginal-posterior stats and, for a single population, the node table
        attrs = {'model': self.label_model, **({'order_overlap': int(self.order_overlap)} if double else {})}
        self.idata['outputs'] = _mcmc_outputs(self.idata, self.grid, band_draws, random_seed, keep, attrs)

        return


    def _inputs_dataset(self, grid, rows):

        """Observation, extinction, prior bounds, full grid axes and the fluxes of the grid nodes in `rows`."""

        # Bounds with a pop dimension for two populations
        multi = grid.bounds.ndim == 3
        bounds_dims = ('pop', 'param', 'limit') if multi else ('param', 'limit')

        return xr.Dataset({'wave': ('pixel', grid.wave),
                           'lum': ('pixel', grid.lum),
                           'lum_err': ('pixel', grid.lum_err),
                           'mask': ('pixel', grid.mask),
                           'red_corr': ('pixel', grid.red_corr),
                           'grid_flux': (('node', 'pixel'), grid.grid_flux[rows]),
                           'age_node': ('node', grid.age_node[rows]),
                           'z_node': ('node', grid.z_node[rows]),
                           'age_axis': ('age_grid', grid.age_log),
                           'z_axis': ('z_grid', grid.z_log),
                           'bounds': (bounds_dims, grid.bounds),
                           **({'grid_neb': (('node', 'pixel'), grid.grid_neb[rows])} if grid.add_nebular else {})},
                          coords={'param': list(PARAM_NAMES), 'limit': ['lower', 'upper'],
                                  **({'pop': list(POP_NAMES)} if multi else {})},
                          attrs={'red_law': str(grid.red_law),
                                 'r_v': float(grid.r_v),
                                 'units_wave': str(self.spec.units_wave),
                                 'units_flux':  str(self.spec.units_flux),
                                 'add_nebular': int(grid.add_nebular),
                                 'mass_ref': self.mass_ref,
                                 **({'distance_mpc': self.distance} if self.distance is not None else {})})


    def _log_mass_offset(self):
        """log(A) -> log10(M/Msun) offset of this observation (flux units, mass_ref and distance), as stored in the
        trace (see trace_log_mass_offset). None for a flux density without a distance or non-physical units."""
        return log_mass_offset(self.spec.units_flux, self.mass_ref, self.distance)


    def _truth_log_offset(self):
        """Mass -> log(A) offset of the true values for this observation's flux units, distance and mass_ref."""
        offset = self._log_mass_offset()
        if offset is None:
            _logger.warning(f'The true mass cannot be converted into log(A) for the "{self.spec.units_flux}" flux '
                            f'units without a distance: log(A) = log10(mass / 1e6) is stored instead.')
        return _truth_offset(offset)


    def save_trace(self, fname, trace=None):

        if trace == None:
            trace = self.idata

        trace.to_netcdf(fname)

        return


def log_likelihood_double(thetas, grid, pair_allowed):
    """Gaussian log-likelihood of the sum of the populations in `thetas` (pop, param), -inf if their nodes are
    missing or break the joint age-Z prior."""

    rows = grid.rows(thetas[:, 0], thetas[:, 1])
    if not pair_allowed(rows[0], rows[1]):
        return -np.inf

    lum, lum_err = grid.lum[grid.mask], grid.lum_err[grid.mask]
    resid = (lum - grid.model_sum(thetas)[grid.mask]) / lum_err

    return -0.5 * (resid @ resid + np.sum(np.log(2 * np.pi * lum_err ** 2)))


def _amp_box(s_y1, s_y2, s_11, s_22, s_12, amp1, amp2):

    """
    Amplitudes minimizing q(a1, a2) = a1^2 s_11 + a2^2 s_22 + 2 a1 a2 s_12 - 2 a1 s_y1 - 2 a2 s_y2 (the chi2 of
    a1 m1 + a2 m2 without its constant term) inside the box amp1 x amp2, the (lo, hi) limits of each amplitude: the
    unconstrained solution if it is inside the box, otherwise the best of the four edges, each solved in 1D and
    clipped. q is convex, so this is the exact bounded minimum. The arrays broadcast; returns a1, a2 and q.
    """

    shape = np.broadcast_shapes(*(np.shape(s) for s in (s_y1, s_y2, s_11, s_22, s_12)))

    with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
        det = s_11 * s_22 - s_12 ** 2
        a1 = (s_y1 * s_22 - s_y2 * s_12) / det
        a2 = (s_y2 * s_11 - s_y1 * s_12) / det
        inside = (det > 0) & (a1 >= amp1[0]) & (a1 <= amp1[1]) & (a2 >= amp2[0]) & (a2 <= amp2[1])

        cands = [(np.where(inside, a1, np.nan), np.where(inside, a2, np.nan))]
        cands += [(e1, np.clip((s_y2 - e1 * s_12) / s_22, *amp2)) for e1 in amp1]
        cands += [(np.clip((s_y1 - e2 * s_12) / s_11, *amp1), e2) for e2 in amp2]
        a1s = np.stack([np.broadcast_to(c1, shape) for c1, _ in cands])
        a2s = np.stack([np.broadcast_to(c2, shape) for _, c2 in cands])
        q = a1s * (a1s * s_11 + 2 * a2s * s_12 - 2 * s_y1) + a2s * (a2s * s_22 - 2 * s_y2)

    best = np.argmin(np.where(np.isfinite(q), q, np.inf), axis=0)[None]
    pick = lambda arr: np.take_along_axis(arr, best, axis=0)[0]

    return pick(a1s), pick(a2s), pick(q)


def _pair_rule(d, bounds, order_overlap=True):

    """
    Joint age-Z prior of two populations with (pop, param, limit) `bounds`: they never share a grid node and, with
    `order_overlap`, on the nodes both prior boxes reach pop1 takes the earlier one (younger, or the lower Z at the
    same age), so swapping the labels does not give a second copy of the same solution. Returns the keyword
    arguments of _pair_allowed.
    """

    overlap = _reachable_nodes(d, bounds[0]) & _reachable_nodes(d, bounds[1])
    rank = np.searchsorted(d.age_log, d.age_node) * d.z_log.size + np.searchsorted(d.z_log, d.z_node)

    if overlap.any():
        rule = ('pop1 takes the younger node (the lower Z at the same age) when both populations are on them' if
                order_overlap else 'only a shared node is excluded, so the two labels can swap there')
        _logger.info(f'The age-Z prior boxes of the two populations share {int(overlap.sum())} grid nodes: {rule}.')
        if order_overlap and not np.allclose(bounds[0, 2:], bounds[1, 2:]):
            _logger.warning(f'The age-Z prior boxes of the two populations share {int(overlap.sum())} grid nodes but '
                            f'their E(B-V) or log(A) bounds differ: the ordering on the shared nodes can exclude '
                            f'solutions without a swapped equivalent. Use order_overlap=False to only exclude a '
                            f'shared node.')

    return dict(overlap=overlap, rank=rank, order=order_overlap)


def _pair_allowed(row1, row2, overlap, rank, order=True):
    """True for the (pop1, pop2) grid-row pairs allowed by the joint age-Z prior of _pair_rule (broadcasts; rows
    of -1, missing nodes, are not allowed)."""
    row1, row2 = np.asarray(row1), np.asarray(row2)
    valid = (row1 >= 0) & (row2 >= 0)
    r1, r2 = np.where(valid, row1, 0), np.where(valid, row2, 0)
    clash = (overlap[r1] & overlap[r2] & (rank[r1] >= rank[r2])) if order else (r1 == r2)
    return valid & ~clash


def _pair_chi2(x1, x2, y, w, amp1, amp2):
    """chi2 of every (row of x1, row of x2) pair of model spectra against `y` with weights `w`, with the two
    amplitudes solved by _amp_box inside their (lo, hi) limits amp1 and amp2. Returns (a1, a2, chi2), each (n1, n2)."""
    wy = w * y
    a1, a2, q = _amp_box((x1 @ wy)[:, None], (x2 @ wy)[None, :], (x1 ** 2 @ w)[:, None], (x2 ** 2 @ w)[None, :],
                         (x1 * w) @ x2.T, amp1, amp2)
    return a1, a2, np.sum(wy * y) + q


def get_initial_values_double(grid, pair_allowed, ebv_step=0.05, max_block=1_000_000):

    """
    Maximum-likelihood two-population solution by exhaustive search: every pair of grid nodes inside the age-Z bounds
    of each population allowed by the joint prior (`pair_allowed`), E(B-V) of each population on a regular grid no
    coarser than `ebv_step` and the two amplitudes solved by bounded weighted least squares (_amp_box). The pairs are
    evaluated in blocks of at most `max_block` combinations. Returns the (pop, param) solution and its chi2.
    """

    lum, lum_err, mask, bounds = grid.lum, grid.lum_err, grid.mask, grid.bounds
    y, w = lum[mask], 1.0 / lum_err[mask] ** 2

    # Search space of each population: the model spectrum of every (node, E(B-V)) combination inside its bounds
    space = []
    for pop, ((t_lo, t_hi), (z_lo, z_hi), (e_lo, e_hi), _) in zip(POP_NAMES, bounds):
        in_box = (grid.age_node >= t_lo) & (grid.age_node <= t_hi) & (grid.z_node >= z_lo) & (grid.z_node <= z_hi)
        if not in_box.any():
            raise SpecSyError(f'No grid nodes inside the {pop} bounds log(age)=({t_lo}, {t_hi}), '
                              f'log10(Z)=({z_lo}, {z_hi}). Available: log(age) {grid.age_log[0]}-{grid.age_log[-1]}, '
                              f'log10(Z) {grid.z_log[0]:.3f}-{grid.z_log[-1]:.3f}.')
        finite = np.isfinite(grid.grid_flux[:, mask]).all(axis=1)
        if (in_box & ~finite).any():
            _logger.warning(f'{int((in_box & ~finite).sum())} of the {int(in_box.sum())} {pop} grid nodes have '
                            f'non-finite fluxes in the fitted pixels. They are excluded from the search.')
        idcs = np.flatnonzero(in_box & finite)

        ebv_grid = np.linspace(e_lo, e_hi, int(np.ceil((e_hi - e_lo) / ebv_step)) + 1)
        trans = grid.red_corr[mask] ** ebv_grid[:, None]                                  # (ebv, pixel)
        x = (grid.grid_flux[idcs][:, mask][:, None, :] * trans[None]).reshape(-1, y.size)  # (node * ebv, pixel)
        space.append((x, np.repeat(idcs, ebv_grid.size), np.tile(ebv_grid, idcs.size)))

    (x1, node1, ebv1), (x2, node2, ebv2) = space
    amp1, amp2 = 10.0 ** bounds[0, 3], 10.0 ** bounds[1, 3]

    # Blocks of pop1 combinations against every pop2 one, keeping the lowest allowed chi2
    step = max(1, max_block // len(x2))
    best_chi2, best = np.inf, None
    for start in range(0, len(x1), step):
        blk = slice(start, start + step)
        a1, a2, chi2 = _pair_chi2(x1[blk], x2, y, w, amp1, amp2)
        chi2 = np.where(pair_allowed(node1[blk, None], node2[None, :]) & np.isfinite(chi2), chi2, np.inf)
        i, j = np.unravel_index(np.argmin(chi2), chi2.shape)
        if chi2[i, j] < best_chi2:
            best_chi2, best = float(chi2[i, j]), (start + i, j, a1[i, j], a2[i, j])

    if best is None:
        raise SpecSyError(f'None of the {len(x1)} x {len(x2)} (node, E(B-V)) combinations of the two populations has '
                          f'a finite chi2 and is allowed by the joint age-Z prior.')

    i, j, a1, a2 = best
    thetas = np.array([[grid.age_node[node1[i]], grid.z_node[node1[i]], ebv1[i], np.log10(a1)],
                       [grid.age_node[node2[j]], grid.z_node[node2[j]], ebv2[j], np.log10(a2)]])

    # Solutions on the edge of the search space
    at_edge = []
    for k, (pop, (_, node, ebv)) in enumerate(zip(POP_NAMES, space)):
        ranges = (('log(age)', grid.age_node[node]), ('log10(Z)', grid.z_node[node]), ('E(B-V)', ebv),
                  ('log(A)', bounds[k, 3]))
        at_edge += [f'{pop} {name}={thetas[k, p]:.3f}' for p, (name, rng) in enumerate(ranges)
                    if (rng.min() < rng.max()) and (np.isclose(thetas[k, p], rng.min())
                                                    or np.isclose(thetas[k, p], rng.max()))]
    if at_edge:
        _logger.warning(f'The initial solution is on the edge of the search space for: {at_edge}. '
                        f'Consider widening the bounds.')

    return thetas, best_chi2


def get_initial_values(lum, lum_err, mask, nodes, bounds, ebv_step=0.005, show_solution=False):

    """
    Maximum-likelihood (log age, log10 Z, E(B-V), log A) inside `bounds` by exhaustive search: every grid node,
    E(B-V) on a regular grid no coarser than `ebv_step`, and the amplitude solved analytically by weighted linear
    least squares (clipped to its bounds). The likelihood normalization term does not depend on theta, so
    minimizing chi2 is equivalent to minimizing the negative log-likelihood.
    `lum` is either a single spectrum (n_pixel,), returning [log_age, log_Z, ebv, log_A], or a stack of flux
    realizations (n_real, n_pixel), returning an (n_real, 4) array with one solution per row.
    """

    a_lo, a_hi = bounds[3]
    single = lum.ndim == 1
    lum = np.atleast_2d(lum)

    # Fitted pixels, grid nodes inside the bounds and the chi2 terms shared by all the flux realizations
    good = mask
    idcs_box, ebv_grid, flux, w, w_trans, s_mm = _chi2_search_space(lum_err, good, nodes, bounds, ebv_step)
    y_arr = lum[:, good]

    n_nan = int((~np.isfinite(flux).all(axis=1)).sum())
    if n_nan > 0:
        _logger.warning(f'{n_nan} of the {idcs_box.size} grid nodes have non-finite fluxes in the fitted pixels. '
                        f'They are excluded from the search.')

    # chi2(A) = s_yy - 2 A s_ym + A^2 s_mm for every (E(B-V), node) pair of each realization
    theta, chi2_min = np.full((y_arr.shape[0], 4), np.nan), np.full(y_arr.shape[0], np.nan)
    for r, y in enumerate(y_arr):
        amp, chi2 = _chi2_amp(y, w, w_trans, flux, s_mm, a_lo, a_hi)

        i_ebv, i_node = np.unravel_index(np.nanargmin(chi2), chi2.shape)
        node = idcs_box[i_node]
        theta[r] = nodes.age_node[node], nodes.z_node[node], ebv_grid[i_ebv], np.log10(amp[i_ebv, i_node])
        chi2_min[r] = chi2[i_ebv, i_node]

    # Solutions on the edge of the search space
    ranges = (('log(age)', nodes.age_node[idcs_box]), ('log10(Z)', nodes.z_node[idcs_box]),
              ('E(B-V)', ebv_grid), ('log(A)', np.array([a_lo, a_hi])))
    on_edge = np.column_stack([(rng.min() < rng.max()) & (np.isclose(theta[:, k], rng.min())
                                                          | np.isclose(theta[:, k], rng.max()))
                               for k, (_, rng) in enumerate(ranges)])
    if on_edge.any():
        if single:
            at_edge = [f'{name}={theta[0, k]:.3f}' for k, (name, _) in enumerate(ranges) if on_edge[0, k]]
            _logger.warning(f'The initial solution is on the edge of the search space for: {at_edge}. '
                            f'Consider widening the bounds.')
        else:
            at_edge = {name: int(n) for (name, _), n in zip(ranges, on_edge.sum(axis=0)) if n > 0}
            _logger.warning(f'{int(on_edge.any(axis=1).sum())} of the {len(theta)} bootstrap solutions are on the '
                            f'edge of the search space (solutions per parameter: {at_edge}). '
                            f'Consider widening the bounds.')

    if show_solution:
        n_dof = int(good.sum()) - theta.shape[1]
        if single:
            print(f'log(age) = {theta[0, 0]:.2f}, log10(Z) = {theta[0, 1]:.3f} (Z = {10 ** theta[0, 1]:.4f}), '
                  f'E(B-V) = {theta[0, 2]:.3f}, log(A) = {theta[0, 3]:.3f}\n'
                  f'chi2 = {chi2_min[0]:.1f}, reduced chi2 = {chi2_min[0] / n_dof:.2f} ({n_dof} dof), '
                  f'searched {idcs_box.size} nodes x {ebv_grid.size} E(B-V) values')
        else:
            mu, sd = np.nanmean(theta, axis=0), np.nanstd(theta, axis=0)
            print(f'{len(theta)} realizations: log(age) = {mu[0]:.2f} +/- {sd[0]:.2f}, '
                  f'log10(Z) = {mu[1]:.3f} +/- {sd[1]:.3f}, E(B-V) = {mu[2]:.3f} +/- {sd[2]:.3f}, '
                  f'log(A) = {mu[3]:.3f} +/- {sd[3]:.3f}\n'
                  f'median reduced chi2 = {np.nanmedian(chi2_min) / n_dof:.2f} ({n_dof} dof), '
                  f'searched {idcs_box.size} nodes x {ebv_grid.size} E(B-V) values')

    return [float(v) for v in theta[0]] if single else theta


def _chi2_search_space(lum_err, mask, nodes, bounds, ebv_step=0.005, pix_weight=None):

    """
    Search space of the exhaustive chi2 minimization on the `mask` pixels: the grid nodes inside the age and
    metallicity bounds, their fluxes, the E(B-V) grid (no coarser than `ebv_step`) and the chi2 terms that do not
    depend on the observed flux (weights, weighted transmission and the model-model term s_mm, (n_ebv, n_node)).
    `pix_weight` (full spectrum length) scales the 1/err^2 weights of the pixels (default: 1).
    """

    (t_lo, t_hi), (z_lo, z_hi), (e_lo, e_hi), _ = bounds

    # Grid nodes inside the age and metallicity bounds
    in_box = ((nodes.age_node >= t_lo) & (nodes.age_node <= t_hi)
              & (nodes.z_node >= z_lo) & (nodes.z_node <= z_hi))
    if not in_box.any():
        raise SpecSyError(f'No grid nodes inside the bounds log(age)={bounds[0]}, log10(Z)={bounds[1]}. '
                          f'Available: log(age) {nodes.age_log[0]}-{nodes.age_log[-1]}, '
                          f'log10(Z) {nodes.z_log[0]:.3f}-{nodes.z_log[-1]:.3f}.')
    idcs_box = np.flatnonzero(in_box)
    flux = nodes.grid_flux[idcs_box][:, mask]

    # Weights, transmission on the E(B-V) grid and the model-model term
    w = 1.0 / lum_err[mask] ** 2
    if pix_weight is not None:
        w = w * pix_weight[mask]
    ebv_grid = np.linspace(e_lo, e_hi, int(np.ceil((e_hi - e_lo) / ebv_step)) + 1)
    trans = nodes.red_corr[mask] ** ebv_grid[:, None]
    w_trans = w * trans
    s_mm = (w_trans * trans) @ (flux ** 2).T

    return idcs_box, ebv_grid, flux, w, w_trans, s_mm


def _chi2_amp(y, w, w_trans, flux, s_mm, a_lo, a_hi):

    """
    chi2(A) = s_yy - 2 A s_ym + A^2 s_mm of the observed spectrum `y` for every (E(B-V), node) pair of the search
    space, with A solved by weighted linear least squares and clipped to [10^a_lo, 10^a_hi]. Returns A and chi2.
    """

    s_ym = (y * w_trans) @ flux.T
    with np.errstate(divide='ignore', invalid='ignore'):
        amp = np.clip(s_ym / s_mm, 10.0 ** a_lo, 10.0 ** a_hi)
    chi2 = np.sum(w * y ** 2) - 2 * amp * s_ym + amp ** 2 * s_mm

    return amp, chi2