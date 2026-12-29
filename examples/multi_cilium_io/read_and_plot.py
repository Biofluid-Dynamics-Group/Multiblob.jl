"""Read the multi_cilium_io run file with h5py; plot each cilium's phase and tip height.

Run the Julia tutorial first: it writes the run file read here. h5py sees every array
with its dimensions in the reverse of the order Julia wrote them.
"""

from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np

output = Path(__file__).resolve().parents[2] / "data" / "examples" / "multi_cilium_io"

with h5py.File(output / "row" / "simulation.vtkhdf", "r") as f:
    times = f["time"][:]
    blob_times = f["blobs/time"][:]
    bodies = f["bodies"]
    n_blobs = bodies.attrs["n_blobs"]
    # A run killed mid-write can hold more rows than /time or /blobs/time lists.
    positions = f["blobs/positions"][: n_blobs * len(blob_times)]
    positions = positions.reshape(len(blob_times), n_blobs, 3)

    phases, tips = [], []
    for group, member in zip(bodies["body_group"].asstr()[:], bodies["body_member"][:]):
        body = bodies[group]
        m = member - 1  # members count from 1
        names = list(body.attrs["phase_state_names"])
        roles = list(body["dof_prescription"].asstr()[m])
        print(
            f"/bodies/{group}: a {body.attrs['body_type'].decode()}, "
            f"state rows {names}, prescribed {roles}"
        )
        phases.append(body["phase_state"][: len(times), m, names.index("phase")])
        tip = body["blob_first"][m] + body["blob_count"][m] - 2  # 0-based last blob
        tips.append(positions[:, tip, 2])

phases = np.array(phases)
offsets = 2 * np.pi * np.arange(len(phases)) / len(phases)
assert np.abs(phases - phases[0] - offsets[:, None]).max() < 1e-8
print(f"all {len(phases)} cilia stay a quarter-cycle apart")

figure, (phase_axis, tip_axis) = plt.subplots(
    2, 1, figsize=(9, 6.4), sharex=True, layout="constrained"
)
for index, (phase, tip) in enumerate(zip(phases, tips), start=1):
    wrapped = np.mod(phase, 2 * np.pi) / (2 * np.pi)
    phase_axis.plot(times, wrapped, label=f"cilium {index}")
    tip_axis.plot(blob_times, tip, marker="o")
phase_axis.set(ylabel=r"$\psi_i / 2\pi$", title="phase of each cilium")
phase_axis.legend(loc="upper left", frameon=False)
tip_axis.set(
    xlabel="$t$", ylabel=r"$z_\mathrm{tip}$", title="tip height at the blob frames"
)
figure.savefig(output / "figures" / "read_and_plot_python.png", dpi=150)
