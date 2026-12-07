# import numpy as np
# import extinction
#
#
# """Plot extinction functions for comparison"""
#
# import matplotlib.pyplot as plt
# from matplotlib import rcParams
# from mpl_toolkits.axes_grid1 import make_axes_locatable
#
# rcParams["font.family"] = "serif"
#
#
# def extinction_figure(wave, a_lambda, residual_from, residual_lims=(-0.1, 0.4), title_text="$R_V = 3.1$"):
#
#     names = list(a_lambda.keys())  # consistent ordering between panels
#     fig = plt.figure(figsize=(8.5, 6.0))
#
#     ax = plt.axes()
#     for name in names:
#         plt.plot(wave, a_lambda[name], label=name)
#     plt.axvline(x=2700.0, ls=":", c="k")
#     plt.axvline(x=3030.3030, ls=":", c="k")
#     plt.axvline(x=9090.9091, ls=":", c="k")
#     plt.axvspan(wave[0], 1150.0, fc="0.8", ec="none", zorder=-1000)
#     plt.axvspan(1150.0, 1250.0, fc="0.9", ec="none", zorder=-1000)
#     plt.text(
#         0.65,
#         0.95,
#         title_text,
#         transform=ax.transAxes,
#         va="top",
#         ha="right",
#         size="x-large",
#     )
#     plt.ylabel(r"Extinction ($A(\lambda)$ / $A_V$)")
#     plt.legend()
#     plt.setp(ax.get_xticklabels(), visible=False)
#
#     divider = make_axes_locatable(ax)
#     axresid = divider.append_axes("bottom", size=2.0, pad=0.2, sharex=ax)
#     for name in names:
#         plt.plot(wave, a_lambda[name] - a_lambda[residual_from])
#     plt.axvline(x=2700.0, ls=":", c="k")
#     plt.axvline(x=3030.3030, ls=":", c="k")
#     plt.axvline(x=9090.9091, ls=":", c="k")
#     plt.axvspan(wave[0], 1150.0, fc="0.8", ec="none", zorder=-1000)
#     plt.axvspan(1150.0, 1250.0, fc="0.9", ec="none", zorder=-1000)
#     plt.xlim(wave[0], wave[-1])
#     plt.ylim(ymin=residual_lims[0], ymax=residual_lims[1])
#     plt.ylabel("residual from " + residual_from)
#     plt.xlabel(r"Wavelength ($\mathrm{\AA}$)")
#
#     # ax.set_xscale("log")
#     # axresid.set_xscale("log")
#     plt.tight_layout()
#     plt.show()
#
#     return fig
#
# wave_arr = np.logspace(np.log10(910.), np.log10(30000.), 2000)
#
# law_dict = {'odonnell94': extinction.odonnell94(wave_arr, 1.0, r_v=3.1),
#             'fitzpatrick99': extinction.fitzpatrick99(wave_arr, 1.0),
#             'fm07': extinction.fm07(wave_arr, 1.0),
#             'ccm89': extinction.ccm89(wave_arr, 1.0, r_v=3.1),
#             'Cal00': extinction.calzetti00(wave_arr, a_v=1.0, r_v=4.05)}
#
# extinction_figure(wave_arr, law_dict, 'fitzpatrick99')
#
#
# # from pathlib import Path
# #
# # from matplotlib import pyplot as plt
# #
# # import lime
# # from specsy.io import load_trace
# # from specsy.models.continua.ssp import StellarBinaries
# # from specsy.models.continua.stellar_synthesis import StellarSynthesis, summary_ssp
# # from specsy.models.continua.nebular_continuum import load_ionization_frame
# # from specsy.plotting.pSSP import ssp_infograph
# #
# # import pyneb as pn
# #
# # laws = pn.RedCorr().getLaws()
# #
# # for law in laws:
# #     print(law)
# #
# #
# # rc = pn.RedCorr()
# #
# # f, ax = plt.subplots(figsize=(8,8))
# # rc.plot(laws = 'all', ax=ax)
# # plt.show()


import lime

fname1 = '/home/vital/Astrodata/SpecSy_tests/SSP_sampling/mock_observation_1.txt'
fname7 = '/home/vital/Astrodata/SpecSy_tests/SSP_sampling/mock_observation_7.txt'

spec1 = lime.Spectrum.from_file(fname1, instrument='text')
spec7 = lime.Spectrum.from_file(fname7, instrument='text')

spec1.plot.spectrum(in_fig=None)
spec1.plot.ax.step(spec7.wave, spec7.flux, label='Obs7', linestyle=':', where='mid')
spec1.plot.ax.legend()
spec1.plot.show()