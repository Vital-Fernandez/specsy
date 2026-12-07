import numpy as np
from matplotlib import pyplot as plt, rc_context
from pathlib import Path
from specsy.models.continua.ssp import StellarBinaries

source = 'bpass'
cube_fname = '/home/vital/Astrodata/BPASS_v2.1/BPASS_v2.1_sb_cube_v1.fits'
bpass_cube = StellarBinaries.from_fits(cube_fname, source=source)
print(bpass_cube)

source = 'VMS_BPASS'
cube_fname = '/home/vital/Astrodata/VMS_BPASS/VMS_BPASS_v1_sb_cube_v2.fits'
vms_cube = StellarBinaries.from_fits(cube_fname, source=source)
print(vms_cube)

# Comparison set-up
pairs = [(6.0, 0.0001), (7.0, 0.0001), (6.0, 0.001), (7.0, 0.001), (6.0, 0.002), (7.0, 0.002)]  # (log age, Z) present in both cubes
bpass_library = None        # e.g. 'v21_sin' if the cube holds several libraries
vms_library = 'VMS_gr'      # e.g. 'VMS_gr', 'VMS_grzsc', 'VMS_gr_neb'
w_lim = (1200, 2000)        # Å; None for the full range
output_folder = None        # e.g. Path('/home/vital/Astrodata/VMS_BPASS/plots')

for age, met in pairs:

    wave_b, flux_b = bpass_cube.get_spectrum(age=age, metallicity=met)
    wave_v, flux_v = vms_cube.get_spectrum(age=age, metallicity=met)

    # Crop and put the VMS spectrum on the BPASS wavelengths for the ratio
    mask_b = np.ones(wave_b.size, bool) if w_lim is None else (wave_b >= w_lim[0]) & (wave_b <= w_lim[1])
    mask_v = np.ones(wave_v.size, bool) if w_lim is None else (wave_v >= w_lim[0]) & (wave_v <= w_lim[1])
    ratio = np.interp(wave_b[mask_b], wave_v, flux_v) / flux_b[mask_b]

    with rc_context({'font.size': 11}):
        fig, (ax, ax_r) = plt.subplots(2, 1, figsize=(10, 6), sharex=True, gridspec_kw={'height_ratios': [3, 1]})

        ax.step(wave_b[mask_b], flux_b[mask_b], where='mid', lw=0.8, color='black', label='BPASS')
        ax.step(wave_v[mask_v], flux_v[mask_v], where='mid', lw=0.8, color='tab:orange', label=vms_library)
        ax.set(yscale='log', ylabel=r'$L_\lambda$ [L$_\odot$ Å$^{-1}$ per $10^6$ M$_\odot$]',
               title=f'log(age) = {age}, Z = {met}')
        ax.legend(fontsize='small')

        ax_r.step(wave_b[mask_b], ratio, where='mid', lw=0.8, color='tab:orange')
        ax_r.axhline(1, color='black', lw=0.8, ls='--')
        ax_r.set(xlabel='Wavelength (Å)', ylabel='VMS / BPASS')

        plt.tight_layout()
        if output_folder is not None:
            fig.savefig(Path(output_folder) / f'bpass_vs_vms_age{age:.2f}_Z{met:g}.png', dpi=200)
        plt.show()

