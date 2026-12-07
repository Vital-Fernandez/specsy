from pathlib import Path
from specsy.models.continua.ssp import StellarBinaries
import numpy as np

from pathlib import Path
import numpy as np
from matplotlib import pyplot as plt, rc_context
from specsy.models.continua.ssp import StellarBinaries


# Data folder
source = 'VMS_BPASS'
source_folder = Path('/home/vital/Astrodata/VMS_BPASS')
spectra_folder = source_folder/'bursts_MP25'
ionization_folder = None
cube_fname = source_folder / f'VMS_BPASS_v1_sb_cube_v2.fits'
qI_fname = source_folder / f'VMS_BPASS_v1_q1_table_v2.txt'

# Generate grid cube from source folder
sb_cube = StellarBinaries.from_source(source, source_folder=spectra_folder, load_spectra=True)
sb_cube.to_fits(cube_fname, libraries=['VMS_gr', 'BPASS_sing'])

# Reload cube
sb_cube = StellarBinaries.from_fits(cube_fname, source=source)
sb_cube.plot.metallicity_age_map()

# # Compute ionization photons
# log_q = sb_cube.ionizing_photons('HI', libraries='v21_sin')
# frame = sb_cube.frame.loc[log_q.index]
# z_list = [('z003', 0.003), ('z002', 0.002), ('z001', 0.001), ('zem4', 1e-4)]
#
# fig, (ax_q, ax_d) = plt.subplots(2, 1, figsize=(8, 7), sharex=True, gridspec_kw={'height_ratios': [2, 1]})
#
# for i, (z_key, met) in enumerate(z_list):
#     ref = np.loadtxt(source_folder/'ionizing' / f'ionizing.{z_key}.dat')
#     mask = (frame['metallicity'] == met).to_numpy()
#     ages, mine = frame.loc[mask, 'age'].to_numpy(), log_q[mask].to_numpy()
#     order = np.argsort(ages)
#     ages, mine = ages[order], mine[order]
#     ref_q = np.interp(ages, ref[:, 0], ref[:, 1])
#     diff = mine - ref_q
#
#     ax_q.plot(ages, mine, color=f'C{i}', label=f'{z_key} specsy')
#     ax_q.plot(ref[:, 0], ref[:, 1], color=f'C{i}', ls='--', label=f'{z_key} BPASS file')
#     ax_d.plot(ages, diff, color=f'C{i}', marker='o', ms=3)
#
#     young = ages < 7.5
#     i_max = np.argmax(np.abs(diff[young]))
#     print(f'{z_key}: max Δ = {diff[young][i_max]:+.4f} dex at log(age) = {ages[young][i_max]:.1f}, '
#           f'median Δ (t < 30 Myr) = {np.median(diff[young]):+.4f} dex')
#
# ax_q.set_ylabel('log Q(H I) [s$^{-1}$]')
# ax_q.legend(ncol=2, fontsize='small')
# ax_d.axhline(0, color='k', lw=0.8)
# ax_d.axvline(7.5, color='grey', ls=':', lw=0.8)
# ax_d.set(xlabel='log(age/yr)', ylabel='Δ log Q (specsy − file)', ylim=(-0.5, 0.5))
# plt.tight_layout()
# plt.show()

sb_cube.to_ionization_table(qI_fname, q_folder=ionization_folder)





# ssp_source = 'VMS_BPASS'
# bin_folder = Path('/home/vital/Astrodata/VMS_BPASS/bursts_MP25')
#
# names = [f.name for f in bin_folder.iterdir() if f.is_file()]
#
# # Load SSPs binaries
# VMS_SSPs = StellarBinaries.from_source(ssp_source, bin_folder, file_list=names, load_spectra=True)
# VMS_SSPs.plot_age_metallicity()
# print(VMS_SSPs)





# import numpy as np
# from pathlib import Path
# from specsy.models.ssp import StellarBinaries
# import re
# import pandas as pd
# import lime
#
# source_folder = Path('/home/vital/Astrodata/VMS_BPASS/bursts_MP25')
# path_list = [f.name for f in source_folder.iterdir() if f.is_file()]
#
# vms_ssp = StellarBinaries.from_source('VMS_BPASS', source_folder, file_list=path_list, load_spectra=True)
#
# vms_ssp = vms_ssp.to_stellar_binaries(libraries=['VMS_gr', 'BPASS_sing'])
# vms_ssp.to_fits('/home/vital/Astrodata/VMS_BPASS/VMS_BPASS_SSP_v1.fits')
# vms_ssp.to_ionization_table('/home/vital/Astrodata/VMS_BPASS/VMS_BPASS_Qtable_v1.txt')
# vms_ssp.plot_age_metallicity()
#
# PATTERNS = [
#     # VMS populations (< 2.5 Myr, up to 300 Msun)
#     re.compile(r'^pop_vms_bpass_(?P<z>z[^_]+)_(?P<age>[\dp]+)myr_M(?P<m_up>\d+)'
#                r'_(?P<mdot>grzsc|gr)(?P<neb>\.neb)?\.dat$'),
#     # Standard BPASS single-star populations (older ages, no VMS)
#     re.compile(r'^bpass_sing_imf135_(?P<m_up>\d+)\.(?P<z>z\w+)\.(?P<age>[\dp]+)myr\.dat$'),
# ]
#
# # Assumed pairing of the two naming schemes into the 3 metallicities (check this)
# Z_GROUP = {'zsmc': 'SMC', 'z002': 'SMC',
#            'z0p1': '0.1Zsun', 'z001': '0.1Zsun',
#            'z0p01': '0.01Zsun', 'z1em4': '0.01Zsun'}
#
# MDOT = {'gr': 'unscaled', 'grzsc': 'Z-scaled', None: None}
#
#
# def parse_file(fname):
#     for pattern in PATTERNS:
#         m = pattern.match(fname)
#         if m:
#             d = m.groupdict()
#             return {'file': fname,
#                     'vms': fname.startswith('pop_vms'),
#                     'z_label': d['z'], 'metallicity': Z_GROUP.get(d['z']),
#                     'age_myr': float(d['age'].replace('p', '.')), 'm_up': int(d['m_up']),
#                     'mass_loss': MDOT[d.get('mdot')], 'nebular': bool(d.get('neb'))}
#     raise ValueError(f'Unrecognized file name: {fname}')
#
#
# df = (pd.DataFrame([parse_file(f) for f in path_list])
#         .sort_values(['metallicity', 'age_myr', 'mass_loss'])
#         .reset_index(drop=True))
#
# print(df)
# lime.save_frame(f'./vms_table.txt', df)
# # print(np.power(10, vms_ssp.ages))
# # print(vms_ssp)
# #
# #
# # high_res = {"figure.dpi": 300,
# #     "figure.figsize": [11, 6],
# #     "axes.titlesize": 14,
# #     "axes.labelsize": 14,
# #     "legend.fontsize": 12,
# #     "xtick.labelsize": 12,
# #     "ytick.labelsize": 12,
# # }
# #
# # ref = pd.read_csv('./martins25_fig11_digitized.csv')
# # vms_ssp.plot_ionizing_hardness(ages_myr=[1, 2], libraries=['VMS_gr', 'VMS_grzsc'], z_sun=0.01, ylim=(1e-9, 1.5),
# #                                energies=(13.6, 100.01),
# #                                lib_labels={'VMS_gr': r'$\dot{M}$ loss not scaled with $Z$',
# #                                            'VMS_grzsc': r'$\dot{M}$ loss scaled with $Z$'},
# #                                fig_cfg=high_res, fname=None, #f'/home/vital/IonizationPhotons_VMS-Martins_AgeMetallicity_v4.png',
# #                                # ref_frame=ref, ref_label='Martins+25 Fig. 11'
# #                                )