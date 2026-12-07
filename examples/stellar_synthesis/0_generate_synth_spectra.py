from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

import lime

from specsy.models.continua.ssp import StellarBinaries
from specsy.models.continua.stellar_synthesis import load_ionization_frame, nebular_continuum
from specsy.models.continua.nebular_continuum import ion_table_grid
from specsy.models.extinction import extinction_curve, DEFAULT_RV, FIXED_RV_LAWS


from scipy.interpolate import RegularGridInterpolator


def population_luminosity(grid, log_age, Z, ebv, mass, ext_law='CCM89', r_v=None, wave_range=(1150, 1800), m_ref=1e6,
                          ion_table=None, plot_interp=False):

    """Reddened luminosity [Lsun/AA] of one population from a BPASS grid, without noise. Returns the wavelength, the
    total (stellar + nebular) luminosity and its nebular part (None without nebular continuum).

    mass        : population mass [Msun]
    ebv         : E(B-V) [mag]
    ext_law     : extinction law, one of specsy.models.extinction.EXT_LAWS
    r_v         : total-to-selective extinction ratio. If None, the tabulated value of the law
    ion_table   : SESAMME ionization table (DataFrame). If given, the population's nebular continuum is added
    plot_interp : plot the grid spectra used in the age-metallicity interpolation
    """

    wave, lum = grid.get_spectrum(log_age, Z, interpolate=True, plot_results=plot_interp)  # Lsun/AA for m_ref
    sel = (wave >= wave_range[0]) & (wave <= wave_range[1])
    wave, lum = wave[sel], lum[sel]

    # Nebular continuum (for m_ref, like the SSP), added before rescaling and reddening as in SESAMME
    neb = None
    if ion_table is not None:
        # log10 Q at (log_age, Z) by bilinear interpolation in (log Z, log age); exact on the table nodes
        tab_z, tab_age, q_mat = ion_table_grid(ion_table)
        log_q = float(RegularGridInterpolator((tab_z, tab_age), q_mat)([[np.log10(Z), log_age]])[0])
        neb = nebular_continuum(wave, [log_q])[0]
        print(f'- Nebular continuum: log(Q) = {log_q:0.3f}, nebular fraction at 1500 A = '
              f'{np.interp(1500, wave, neb / (lum + neb)):0.3f}')
        lum = lum + neb

    # Rescaling and reddening, with klam = A_lambda / E(B-V)
    klam = extinction_curve(wave, ext_law, r_v)
    r_v_used = DEFAULT_RV[ext_law] if (r_v is None or ext_law in FIXED_RV_LAWS) else r_v
    print(f'- Reddening: {ext_law}, R_V = {r_v_used:0.2f}, E(B-V) = {ebv:0.3f}')
    scale = (mass / m_ref) * np.power(10.0, -0.4 * ebv * klam)

    return wave, lum * scale, None if neb is None else neb * scale

def mock_observation(grid, pops, dist_mpc, masks, ext_law='CCM89', r_v=None, snr=10.0, wave_range=(1150, 1800),
                     m_ref=1e6, seed=42, ion_table=None, plot_interp=False, plot_comps=False, title=None):

    """Mock cluster observation from a BPASS grid: the sum of one or more populations plus noise.

    pops        : list of dicts with log_age, metallicity, ebv and mass [Msun], one per population (each with its
                  own nebular continuum and E(B-V))
    dist_mpc    : distance [Mpc]
    ext_law     : extinction law, shared by the populations
    r_v         : total-to-selective extinction ratio. If None, the tabulated value of the law
    snr         : S/N per wavelength bin of the total spectrum (scalar or array matching the cut wavelength grid)
    masks       : (wmin, wmax) intervals in Angstrom flagged as bad (mask=True -> excluded)
    ion_table   : SESAMME ionization table (DataFrame). If given, the nebular continuum is added
    plot_comps  : plot the mock spectrum with the contribution of each population
    """

    rng = np.random.default_rng(seed)

    # Noiseless reddened luminosity of each population (and its nebular part) and their sum
    lum_pops, neb_pops = [], []
    for pop in pops:
        wave, lum_k, neb_k = population_luminosity(grid, pop['log_age'], pop['metallicity'], pop['ebv'], pop['mass'],
                                                   ext_law, r_v, wave_range, m_ref, ion_table, plot_interp)
        lum_pops.append(lum_k)
        neb_pops.append(neb_k)
    lum_red = np.sum(lum_pops, axis=0)

    # Noise (Gaussian, sigma = total flux / SNR)
    sigma = lum_red / snr
    lum_obs = lum_red + rng.normal(0, sigma)

    # Observed flux [erg/s/cm2/AA] per unit luminosity [Lsun/AA] (inverse of LiMe's flux -> luminosity factor)
    to_flux = 1 / lime.tools.flux_to_luminosity(1.0, 0.0, 'FLAM', dist_mpc)[0]

    # Mock spectrum with the contribution of each population
    if plot_comps:
        components = [(lum_k * to_flux, None if neb_k is None else neb_k * to_flux) for lum_k, neb_k in zip(lum_pops, neb_pops)]
        labels = [f'{"SSP" if len(pops) == 1 else f"pop{k + 1}"}: log(age) = {pop["log_age"]:.2f}, '
                  f'Z = {pop["metallicity"]:.5f}, E(B-V) = {pop["ebv"]:.2f}, M = {pop["mass"]:.2e} Msun'
                  for k, pop in enumerate(pops)]
        plot_components(wave, lum_obs * to_flux, components, labels, masks, title)

    spec = lime.Spectrum(wave, lum_obs * to_flux, sigma * to_flux, redshift=0)
    spec = spec.retrieve.spectrum(mask_intvls=masks)

    return spec

def plot_components(wave, flux_obs, components, labels, masks=None, title=None):
    """Mock spectrum with the noiseless contribution of each population (dotted), its nebular continuum (dash-dot)
    and their sum. components: list of (total, nebular or None) flux arrays, one per population."""

    fig, ax = plt.subplots(figsize=(12, 5))
    ax.step(wave, flux_obs, where='mid', color='black', lw=0.8, label='Mock observation')
    ax.step(wave, np.sum([total for total, _ in components], axis=0), where='mid', color='royalblue', lw=1,
            label='Sum of populations')

    for k, ((total, neb), label) in enumerate(zip(components, labels)):
        ax.step(wave, total, where='mid', color=f'C{k + 1}', lw=1, ls=':', label=label)
        if neb is not None:
            ax.step(wave, neb, where='mid', color=f'C{k + 1}', lw=0.8, ls='-.',
                    label=f'{label.split(":")[0]} nebular continuum')

    for wmin, wmax in masks or []:
        ax.axvspan(wmin, wmax, color='lightgrey', alpha=0.5, lw=0)

    ax.set(xlabel=r'Wavelength ($\AA$)', ylabel=r'Flux (erg s$^{-1}$ cm$^{-2}$ $\AA^{-1}$)', title=title)
    ax.legend(loc='upper right', fontsize='small')
    plt.tight_layout()
    plt.show()

    return


# Inputs
bpass_pname = Path('/home/vital/Astrodata/Stellar_libraries/BPASS_v2.3/SESAMME_BAPSS-AP_v3.fits')
bpass_grid = StellarBinaries.from_fits(bpass_pname)

# Ionizing photon rates for the nebular continuum
ion_pname = Path('/home/vital/Astrodata/Stellar_libraries/BPASS_v2.3/Demo_Q_Table.txt')
ion_table = load_ionization_frame(ion_pname)

synth_file = Path('synth_stellar_sample.toml')
cfg = lime.load_cfg(synth_file)
results_folder = Path('/home/vital/Astrodata/SpecSy_tests/SSP_sampling')

# Plot switches
plot_interp = False   # grid spectra used in the interpolation (one figure per observation)
plot_spec = False     # final mock spectrum
plot_comps = True     # mock spectrum with the contribution of each population

# Generate all the mock observations in the configuration file
for synth_spec, synth_dict in cfg.items():

    print(f'\n{synth_spec}')

    # Parameters of each population (pops.popN.params)
    pops = [pop['params'] for pop in synth_dict['pops'].values()]
    obj_spec = mock_observation(bpass_grid, pops, synth_dict['distance'], synth_dict.get('masks'),
                                ext_law=synth_dict.get('ext_law', 'CCM89'), r_v=synth_dict.get('R_v'),
                                ion_table=ion_table if synth_dict.get('add_nebular', False) else None,
                                plot_interp=plot_interp, plot_comps=plot_comps, title=synth_spec)
    if plot_spec:
        obj_spec.plot.spectrum()

    obj_spec.save_spectrum(results_folder / f'{synth_spec}.txt')