from logging import getLogger

import numpy as np
import pandas as pd
from astropy import units as u, constants as const

from specsy.io import SpecSyError
from specsy.models.ssp import SSPGrid
from specsy.models.extinction import extinction_curve
from specsy.models.nebular_continuum import (nebular_continuum, ion_table_log_q, load_ionization_frame,
                                             NEB_GAMMA_WAVE, NEB_GAMMA_COEF)
from specsy.models.stellar_synthesis import analysis_type, posterior_thetas, MCMC_TYPES

_logger = getLogger('SpecSy')

LSUN_CGS = u.Lsun.to(u.erg / u.s)                                   # 3.828e33 erg/s
C_AA = const.c.to(u.AA / u.s).value                                 # 2.998e18 A/s
FOUR_PI_D10_CM2 = 4 * np.pi * (10 * u.pc).to(u.cm).value ** 2       # 4 pi (10 pc)^2 in cm^2

# Calzetti, Kinney & Storchi-Bergmann (1994) UV continuum windows (A)
CALZETTI94_WINDOWS = np.array([[1268., 1284.], [1309., 1316.], [1342., 1371.], [1407., 1515.], [1562., 1583.],
                               [1677., 1740.], [1760., 1833.], [1866., 1890.], [1930., 1950.], [2400., 2580.]])


def uv_beta(wave, lum, windows=CALZETTI94_WINDOWS):

    """
    UV continuum slope beta (L_lambda proportional to lambda**beta) from a straight line fit of log10(L_lambda) versus
    log10(lambda) on the pixels inside the continuum windows.

    Parameters
    ----------
    wave : array_like
        Rest-frame wavelength in Angstrom (ascending).
    lum : array_like
        Luminosity density per unit wavelength (any units: they only change the intercept). A 2D array
        (n_spectra, n_wave) returns one slope per row.
    windows : array_like, optional
        (n_windows, 2) lower and upper limits of the continuum windows in Angstrom. Default is the ten windows of
        Calzetti et al. (1994), 1268-2580 A.

    Returns
    -------
    float or numpy.ndarray
        UV slope(s) beta.

    Examples
    --------
    >>> uv_beta(wave, lum)
    >>> uv_beta(wave, lum, windows=CALZETTI94_WINDOWS[:6])  # 1268-1740 A only
    """

    wave, lum = np.asarray(wave, dtype=float), np.asarray(lum, dtype=float)
    windows = np.atleast_2d(windows)
    in_win = (wave >= windows[:, :1]) & (wave <= windows[:, 1:])            # (n_windows, n_wave)

    if (wave[0] > windows.min()) or (wave[-1] < windows.max()):
        raise SpecSyError(f'The {wave[0]:.0f}-{wave[-1]:.0f} A spectrum does not cover the {windows.min():.0f}-'
                          f'{windows.max():.0f} A UV slope windows.')
    if in_win.any(axis=1).sum() < 2:
        raise SpecSyError('Fewer than two UV slope windows have pixels: the wavelength sampling is too coarse.')

    pix = in_win.any(axis=0)
    beta = np.polyfit(np.log10(wave[pix]), np.log10(np.atleast_2d(lum)[:, pix]).T, 1)[0]

    return beta[0] if lum.ndim == 1 else beta


def uv_abs_magnitude(wave, lum, center=1500., width=100.):

    """
    Absolute AB magnitude of the UV continuum, M_UV, through a top-hat filter centred at `center`.

    The photon-weighted mean luminosity density per unit frequency in the filter

    ``<L_nu> = int L_lambda lambda dlambda / (c int dlambda / lambda)``

    is placed at 10 pc: ``M_UV = -2.5 log10( <L_nu> / (4 pi (10 pc)^2) ) - 48.60``.

    Parameters
    ----------
    wave : array_like
        Rest-frame wavelength in Angstrom (ascending).
    lum : array_like
        Luminosity density in Lsun/A. A 2D array (n_spectra, n_wave) returns one magnitude per row.
    center : float, optional
        Filter central wavelength in Angstrom. Default is 1500.
    width : float, optional
        Filter width in Angstrom. Default is 100 (1450-1550 A).

    Returns
    -------
    float or numpy.ndarray
        Absolute UV magnitude(s) in the AB system.

    Examples
    --------
    >>> uv_abs_magnitude(wave, lum)
    >>> uv_abs_magnitude(wave, lum, center=1600., width=200.)
    """

    wave, lum = np.asarray(wave, dtype=float), np.asarray(lum, dtype=float)
    lo, hi = center - width / 2, center + width / 2
    if (wave[0] > lo) or (wave[-1] < hi):
        raise SpecSyError(f'The {wave[0]:.0f}-{wave[-1]:.0f} A spectrum does not cover the {lo:.0f}-{hi:.0f} A '
                          f'M_UV filter.')

    # Pixels inside the filter plus the linearly interpolated values at its edges
    edges = np.array([lo, hi])
    i = np.clip(np.searchsorted(wave, edges), 1, wave.size - 1)
    t = (edges - wave[i - 1]) / (wave[i] - wave[i - 1])
    lum_edges = lum[..., i - 1] * (1 - t) + lum[..., i] * t
    inside = (wave > lo) & (wave < hi)
    x = np.concatenate([[lo], wave[inside], [hi]])
    y = np.concatenate([lum_edges[..., :1], lum[..., inside], lum_edges[..., 1:]], axis=-1)

    lnu = np.trapezoid(y * x, x, axis=-1) / (C_AA * np.trapezoid(1.0 / x, x))     # Lsun/Hz

    return -2.5 * np.log10(lnu * LSUN_CGS / FOUR_PI_D10_CM2) - 48.60


def ssp_uv_properties(idata, stellar_binaries, n_draws=1000, seed=None, ion_frame=None, gamma_table=None,
                      windows=CALZETTI94_WINDOWS, center=1500., width=100., ratio_tol=0.02, **params):

    """
    M_UV and UV beta slope of an SSP_sampler fit, computed on the fitted model rebuilt over the UV.

    The fitted grid only covers the observed wavelength range, so the model of each grid node is rebuilt from the
    full-range spectrum in `stellar_binaries`, with the same amplitude, E(B-V), extinction law and (if it was
    fitted) nebular continuum. Both quantities are computed for the best fit and for random posterior draws (which
    marginalizes over the grid nodes), with (observed) and without (intrinsic) the fitted extinction. For two
    populations they are measured on the sum of both.

    Parameters
    ----------
    idata : InferenceData
        Trace from SSP_sampler.sample, prepare_double_inputs + sample, or fit_age_Z_grid (best fit only).
    stellar_binaries : StellarBinaries
        Loaded SSP set the fitted grid was taken from, before cropping to the observed range. It must cover the
        UV windows and the M_UV filter.
    n_draws : int, optional
        Number of posterior draws. Default is 1000.
    seed : int, optional
        Seed of the posterior draw selection.
    ion_frame : pandas.DataFrame or path, optional
        Ionization table used in the fit. Required if the fit included the nebular continuum.
    gamma_table : tuple, optional
        (wave, coefficients) of the nebular continuum emissivity, as in the fit. Default is the SpecSy table.
    windows : array_like, optional
        UV slope windows in Angstrom. Default is Calzetti et al. (1994).
    center, width : float, optional
        M_UV top-hat filter in Angstrom. Default is 1500 and 100.
    ratio_tol : float, optional
        Maximum relative difference between the rebuilt node spectra and the fitted grid fluxes, over the observed
        range, before a warning is issued (it flags a different library or SSP set). Default is 0.02.
    **params
        Frame selection used in the fit (e.g. library='BPASS_bin'), passed to StellarBinaries.get_spectrum.

    Returns
    -------
    summary : pandas.DataFrame
        Best fit and posterior p16, p50, p84 of beta, M_UV, beta_0 and M_UV_0 (the last two without extinction).
    draws : pandas.DataFrame
        The same quantities for each posterior draw (empty for an age-Z grid trace).

    Examples
    --------
    >>> summary, draws = ssp_uv_properties(trace, sb_full, library='BPASS_bin')
    >>> summary, draws = ssp_uv_properties(trace, sb_full, ion_frame='ion_table.txt', library='BPASS_bin')
    """

    # The model must be a luminosity density in Lsun/A
    units_flux = idata.inputs.attrs.get('units_flux')
    if (units_flux is None) or (u.Unit(units_flux) != u.Lsun / u.AA):
        raise SpecSyError(f'The fit flux units are "{units_flux}". M_UV requires a rest-frame luminosity in Lsun/A.')

    d = SSPGrid.from_idata(idata)
    a_type = analysis_type(idata)

    # Best fit and posterior draws as (sample, pop, param)
    best = np.asarray(idata.outputs['theta'].values, dtype=float).reshape(1, -1, 4)
    draws = np.empty((0, best.shape[1], 4))
    if a_type in MCMC_TYPES:
        theta = posterior_thetas(idata)
        theta = theta.reshape(-1, *theta.shape[2:])
        idx = np.random.default_rng(seed).choice(len(theta), size=min(n_draws, len(theta)), replace=False)
        draws = theta[idx]
    thetas = np.concatenate([best, draws])

    # Grid nodes used by the draws (rows of d.grid_flux)
    rows = d.rows(thetas[..., 0].ravel(), thetas[..., 1].ravel()).reshape(thetas.shape[:2])
    ok = (rows >= 0).all(axis=1)
    if not ok[0]:
        raise SpecSyError('The best fit node is missing from the trace grid.')
    if not ok.all():
        _logger.warning(f'{int((~ok).sum())} posterior draws fall on missing grid nodes. They are excluded.')
    thetas, rows = thetas[ok], rows[ok]
    node_rows, pos = np.unique(rows, return_inverse=True)
    pos = pos.reshape(rows.shape)

    # Full-range spectra of those nodes, cropped to the UV
    frame = stellar_binaries.frame.loc[stellar_binaries._select(**params)]
    frame_ages, frame_mets = np.unique(frame['age']), np.unique(frame['metallicity'])
    w_lo = min(np.min(windows), center - width / 2) - 20.
    w_hi = max(np.max(windows), center + width / 2) + 20.

    wave_uv, flux_uv = None, []
    for row in node_rows:
        age = frame_ages[np.argmin(np.abs(frame_ages - d.age_node[row]))]
        met = frame_mets[np.argmin(np.abs(np.log10(frame_mets) - d.z_node[row]))]
        wave, flux = stellar_binaries.get_spectrum(age, met, **params)

        if (wave[0] > w_lo) or (wave[-1] < w_hi):
            raise SpecSyError(f'The SSP spectra cover {wave[0]:.0f}-{wave[-1]:.0f} A, not the {w_lo:.0f}-{w_hi:.0f} A '
                              f'UV range. Please use the StellarBinaries before cropping it to the observation.')

        # Same SSP as in the fit: compare with the fitted stellar flux over the observed range
        stellar_fit = d.grid_flux[row] - (d.grid_neb[row] if d.add_nebular else 0.0)
        good = np.isfinite(stellar_fit) & (stellar_fit > 0) & (d.wave >= wave[0]) & (d.wave <= wave[-1])
        ratio = np.median(np.interp(d.wave[good], wave, flux) / stellar_fit[good])
        if abs(ratio - 1) > ratio_tol:
            _logger.warning(f'The full-range spectrum of log(age)={age:.2f}, Z={met:.5f} differs from the fitted grid '
                            f'by a median factor of {ratio:.3f}. Check the library selection: {params}.')

        uv = (wave >= w_lo) & (wave <= w_hi)
        wave_uv = wave[uv] if wave_uv is None else wave_uv
        flux_uv.append(flux[uv] if wave[uv].size == wave_uv.size else np.interp(wave_uv, wave, flux))
    flux_uv = np.array(flux_uv)

    # Nebular continuum of each node, set by its Q as in the fit
    if d.add_nebular:
        if ion_frame is None:
            raise SpecSyError('The fit included the nebular continuum: please provide the same ion_frame.')
        if isinstance(ion_frame, (str, bytes)) or hasattr(ion_frame, '__fspath__'):
            ion_frame = load_ionization_frame(ion_frame)
        log_q = ion_table_log_q(ion_frame, d.age_node[node_rows], d.z_node[node_rows])
        gamma_table = (NEB_GAMMA_WAVE, NEB_GAMMA_COEF) if gamma_table is None else gamma_table
        flux_uv = flux_uv + nebular_continuum(wave_uv, log_q, *gamma_table)

    # Fitted model in the UV: sum over populations of A * flux * 10^(-0.4 k(lambda) E(B-V))
    red_uv = np.power(10.0, -0.4 * extinction_curve(wave_uv, d.red_law, d.r_v))
    amp = np.power(10.0, thetas[..., 3, None])
    model_0 = np.sum(amp * flux_uv[pos], axis=1)
    model = np.sum(amp * flux_uv[pos] * np.power(red_uv, thetas[..., 2, None]), axis=1)

    values = pd.DataFrame({'beta': uv_beta(wave_uv, model, windows),
                           'M_UV': uv_abs_magnitude(wave_uv, model, center, width),
                           'beta_0': uv_beta(wave_uv, model_0, windows),
                           'M_UV_0': uv_abs_magnitude(wave_uv, model_0, center, width)})

    draws_df = values.iloc[1:].reset_index(drop=True)
    summary = pd.DataFrame({'best': values.iloc[0]})
    if len(draws_df):
        summary[['p16', 'p50', 'p84']] = draws_df.quantile([0.16, 0.50, 0.84]).T.to_numpy()

    return summary, draws_df