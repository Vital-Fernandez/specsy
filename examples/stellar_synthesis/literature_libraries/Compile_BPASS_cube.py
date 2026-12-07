from pathlib import Path
import numpy as np
from matplotlib import pyplot as plt, rc_context
from specsy.models.continua.ssp import StellarBinaries


# Data folder
source = 'bpass'
source_folder = Path('/home/vital/Astrodata/BPASS_v2.1')
spectra_folder = source_folder/'BPASSv2.1_imf135_100'
ionization_folder = source_folder/'ionizing'
cube_fname = source_folder / f'BPASS_v2.1_sb_cube_v1.fits'
qI_fname = source_folder / f'BPASS_v2.1_q1_table_v1.txt'

# Generate grid cube from source folder
sb_cube = StellarBinaries.from_source(source, source_folder=spectra_folder, load_spectra=True)
sb_cube.to_fits(cube_fname)

# Reload cube
sb_cube = StellarBinaries.from_fits(cube_fname, source=source)
sb_cube.plot.metallicity_age_map()

# Compute ionization photons
log_q = sb_cube.ionizing_photons('HI', libraries='v21_sin')
frame = sb_cube.frame.loc[log_q.index]
z_list = [('z003', 0.003), ('z002', 0.002), ('z001', 0.001), ('zem4', 1e-4)]

fig, (ax_q, ax_d) = plt.subplots(2, 1, figsize=(8, 7), sharex=True, gridspec_kw={'height_ratios': [2, 1]})

for i, (z_key, met) in enumerate(z_list):
    ref = np.loadtxt(source_folder/'ionizing' / f'ionizing.{z_key}.dat')
    mask = (frame['metallicity'] == met).to_numpy()
    ages, mine = frame.loc[mask, 'age'].to_numpy(), log_q[mask].to_numpy()
    order = np.argsort(ages)
    ages, mine = ages[order], mine[order]
    ref_q = np.interp(ages, ref[:, 0], ref[:, 1])
    diff = mine - ref_q

    ax_q.plot(ages, mine, color=f'C{i}', label=f'{z_key} specsy')
    ax_q.plot(ref[:, 0], ref[:, 1], color=f'C{i}', ls='--', label=f'{z_key} BPASS file')
    ax_d.plot(ages, diff, color=f'C{i}', marker='o', ms=3)

    young = ages < 7.5
    i_max = np.argmax(np.abs(diff[young]))
    print(f'{z_key}: max Δ = {diff[young][i_max]:+.4f} dex at log(age) = {ages[young][i_max]:.1f}, '
          f'median Δ (t < 30 Myr) = {np.median(diff[young]):+.4f} dex')

ax_q.set_ylabel('log Q(H I) [s$^{-1}$]')
ax_q.legend(ncol=2, fontsize='small')
ax_d.axhline(0, color='k', lw=0.8)
ax_d.axvline(7.5, color='grey', ls=':', lw=0.8)
ax_d.set(xlabel='log(age/yr)', ylabel='Δ log Q (specsy − file)', ylim=(-0.5, 0.5))
plt.tight_layout()
plt.show()

sb_cube.to_ionization_table(qI_fname, q_folder=ionization_folder)