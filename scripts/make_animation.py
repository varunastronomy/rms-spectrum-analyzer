"""Create the synthetic RMS Spectrum Analyzer documentation animation."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter


def main():
    rng = np.random.default_rng(21)
    frequency = np.geomspace(.02, 100, 90)
    energies = np.array([.8, 1.5, 3, 5, 8, 12])
    rms = np.array([.06, .075, .105, .13, .115, .09])
    spectra = [(0.035 + .008*i) * frequency**-.7 + rng.uniform(.0002, .002, frequency.size) for i in range(len(energies))]
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 4.5), facecolor="#061225")
    for ax in (left, right): ax.set_facecolor("#091a31"); ax.tick_params(colors="white")
    pds, = left.loglog([], [], color="#4fddff"); rms_line, = right.plot([], [], "o-", color="#b47cff")
    left.axvspan(.1, 10, color="#33d6c5", alpha=.15); left.set(xlabel="Frequency (Hz)", ylabel="Synthetic fractional-rms power")
    right.set(xlabel="Energy (keV)", ylabel="Synthetic fractional RMS", xlim=(0, 13), ylim=(0, .16))
    fig.suptitle("Synthetic energy-resolved RMS workflow — not observational data", color="white"); fig.tight_layout()
    def update(frame):
        index = min(frame // 10, len(energies) - 1)
        stop = frame % 10 + 1
        pds.set_data(frequency, spectra[index])
        rms_line.set_data(energies[:index+1], rms[:index+1])
        left.set_title(f"Energy band {energies[index]:g} keV", color="white")
        return pds, rms_line
    anim = FuncAnimation(fig, update, frames=len(energies)*10, interval=90)
    anim.save(Path(__file__).resolve().parents[1] / "assets/rms-spectrum-workflow.gif", writer=PillowWriter(fps=12), dpi=80)
    plt.close(fig)


if __name__ == "__main__": main()
