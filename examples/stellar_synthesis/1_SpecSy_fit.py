from pathlib import Path
import lime
from specsy.io import load_trace
from specsy.models.continua.ssp import StellarBinaries
from specsy.models.continua.stellar_synthesis import StellarSynthesis, summary_ssp
from specsy.models.continua.nebular_continuum import load_ionization_frame
from specsy.plotting.pSSP import ssp_infograph


# Stellar grid properties
bpass_pname = Path('/home/vital/Astrodata/Stellar_libraries/BPASS_v2.3/SESAMME_BAPSS-AP_v3.fits')
bpass_grid = StellarBinaries.from_fits(bpass_pname)

# Nebular continuum
ion_pname = Path('/home/vital/Astrodata/Stellar_libraries/BPASS_v2.3/Demo_Q_Table.txt')
ion_frame = load_ionization_frame(ion_pname)

# Configuration and results folder (mock spectra are read from and results saved to the same place)
synth_file = Path('synth_stellar_sample.toml')
mock_obs_cfg = lime.load_cfg(synth_file)

# Sampling configuration
sampling_fname = Path('./ssp_sampler_cfg.toml')
sampler_cfg = lime.load_cfg(sampling_fname)

# Outputs configuration
results_folder = Path('/home/vital/Astrodata/SpecSy_tests/SSP_sampling')

# Line bands to diagnose the fitting quality and population regions
lines_df = lime.lines_frame(line_list=['C3_1176A', 'C4_1548A', 'N5_1239A', 'He2_1640A'])
lines_df[['w3', 'w4']] += [-20, 20]

# Fit all the mock observations in the configuration file, one after another
for i, (synth_spec, synth_dict) in enumerate(mock_obs_cfg.items()):

    if synth_spec == 'mock_observation_5':

        print(f'\n{synth_spec}')
        version = 'v3'
        spec_pname = results_folder / f'{synth_spec}.txt'
        trace_pname = results_folder / f'{synth_spec}_trace_{version}'
        summ_pname = results_folder/f'{synth_spec}_sampling_summary_{version}.txt'

        # Get the configuration of the fitting
        double_pop = synth_dict.get('double_population', False)
        add_nebular = synth_dict.get('add_nebular', False)
        distance = synth_dict['distance']
        ext_law = synth_dict.get('ext_law', 'CCM89')
        r_v = synth_dict.get('R_v')
        dust_screen = synth_dict.get('dust_screen_model', True)
        cfg_name = 'W512_x2' #'W512_x2_extra' if double_pop else 'Z8_double'

        # Truth values and prior bounds of each population
        pops = synth_dict['pops']
        truth = {name: pop['params'] for name, pop in pops.items()}
        prior_bounds = {name: pop['bounds'] for name, pop in pops.items() if 'bounds' in pop} or None

        if not double_pop:
            truth = truth['pop1']
            prior_bounds = None if prior_bounds is None else prior_bounds['pop1']

        # Load the mock spectrum
        spec = lime.Spectrum.from_file(spec_pname, instrument='text')
        spec.unit_conversion(distance=distance)
        wave_arr, flux_arr, err_arr, mask_arr = spec.retrieve.spectrum(return_arrays=True)

        # Grid nodes on the observed wavelengths
        obj_ssp = bpass_grid.to_stellar_binaries(wmin=wave_arr[0], wmax=wave_arr[-1])

        # Sampling
        sampler = StellarSynthesis(spec, obj_ssp, red_law=ext_law, r_v=r_v, distance=distance)

        sampler.prepare_inputs(prior_bounds=prior_bounds, add_nebular=add_nebular,
                               ion_frame=ion_frame, p0_bootstrap=True, double_population=double_pop,
                               rng_seed=42, plot_results=False)

        # Run Stellar population synthesis
        trace = sampler.sample(**sampler_cfg[cfg_name], truth_dict=truth)

        # Save the results
        sampler.save_trace(trace_pname)

        # Reload the data
        trace_data = load_trace(trace_pname)

        # Measurements summary
        results_df = summary_ssp(trace_data, truth_dict=truth, fname=summ_pname)

        # Interactive plot to compare the fitted population with the input spectrum
        ssp_infograph(trace_data, title=synth_spec, solar_Z=True, show_grid=True, residual_df=lines_df, show_stellar=False,
                      stellar_mass=True, scatter_matrix=False, show_nebular=True)