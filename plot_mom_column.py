import argparse

import numpy as np
import matplotlib.pyplot as plt

parser = argparse.ArgumentParser(description='Plot the 1D column test (example 2) of src_mom/main.f90')
parser.add_argument('files', nargs='*', default=['mom_column.txt'])
parser.add_argument('--output', help='save to this file instead of plotting to screen')
args = parser.parse_args()

fig, axes = plt.subplots(1, 4, figsize=(14, 4.5), sharey=True)
col = plt.get_cmap('tab10')

for i, fname in enumerate(args.files):
  data = np.loadtxt(fname)
  p = data[:,2]/1e5
  ls = ('solid', 'dashed', 'dotted', 'dashdot')[i % 4]
  name = '' if len(args.files) == 1 else ' ' + fname

  axes[0].plot(data[:,5], p, c=col(0), ls=ls, label='haze' + name)
  axes[0].plot(data[:,6], p, c=col(1), ls=ls, label='precursor' + name)
  axes[0].plot(data[:,7], p, c=col(2), ls=ls, label='activated' + name)
  for ax, y in zip(axes[1:], (data[:,8], data[:,9], data[:,10])):
    ax.plot(y, p, c=col(0), ls=ls)

labels = (r'$q$ [g g$^{-1}$]', r'$N_{\rm h}$ [cm$^{-3}$]', r'$r_{\rm h}$ [$\mu$m]', r'$v_{\rm f}$ [cm s$^{-1}$]')
for ax, lab in zip(axes, labels):
  ax.set_xscale('log')
  ax.set_xlabel(lab)
  if ax is not axes[2]:
    top = max(np.nanmax(l.get_xdata()) for l in ax.lines)
    ax.set_xlim(top*1e-12, top*3.0)
axes[0].set_yscale('log')
axes[0].set_ylim(p.max(), p.min())
axes[0].set_ylabel(r'$p_{\rm gas}$ [bar]')
axes[0].legend(fontsize=8)

fig.tight_layout()

if args.output:
  fig.savefig(args.output, dpi=150)
else:
  plt.show()
