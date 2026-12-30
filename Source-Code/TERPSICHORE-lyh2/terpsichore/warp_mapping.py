"""NVIDIA Warp FP64 projection of all nonuniform VMTOBO angular moments.

One cooperative block owns a (surface, mode) pair. Lanes sweep the angular
samples in strided order, sharing the same phase across all ten channels.
A single launch covers every pair, with no phase tensor or global atomics.
"""
import numpy as np
import warp as wp


@wp.kernel(enable_backward=False)
def _project(
    theta: wp.array2d(dtype=wp.float64),
    phi: wp.array2d(dtype=wp.float64),
    modes: wp.array2d(dtype=wp.float64),
    values: wp.array3d(dtype=wp.float64),
    result: wp.array3d(dtype=wp.float64),
):
    i, l, lane = wp.tid()
    m = modes[l, 0]
    n = modes[l, 1]
    scale = modes[l, 2]
    a0 = wp.float64(0.0)
    a1 = wp.float64(0.0)
    a2 = wp.float64(0.0)
    a3 = wp.float64(0.0)
    a4 = wp.float64(0.0)
    a5 = wp.float64(0.0)
    a6 = wp.float64(0.0)
    a7 = wp.float64(0.0)
    a8 = wp.float64(0.0)
    a9 = wp.float64(0.0)
    # CPU launch_tiled has one effective lane; do not hardcode the CUDA stride.
    for j in range(lane, theta.shape[1], wp.block_dim()):
        phase = m * theta[i, j] - n * phi[i, j]
        co = wp.cos(phase)
        a0 += co * values[i, 0, j]
        a1 += co * values[i, 1, j]
        a2 += co * values[i, 2, j]
        a3 += co * values[i, 3, j]
        a4 += co * values[i, 4, j]
        a5 += co * values[i, 5, j]
        a6 += co * values[i, 6, j]
        a7 += co * values[i, 7, j]
        a8 += co * values[i, 8, j]
        a9 += wp.sin(phase) * values[i, 9, j]
    # Each reduction must be reached by every lane, even past a short tail.
    wp.tile_store(result[i, l], wp.tile_sum(wp.tile(a0 * scale)), offset=0)
    wp.tile_store(result[i, l], wp.tile_sum(wp.tile(a1 * scale)), offset=1)
    wp.tile_store(result[i, l], wp.tile_sum(wp.tile(a2 * scale)), offset=2)
    wp.tile_store(result[i, l], wp.tile_sum(wp.tile(a3 * scale)), offset=3)
    wp.tile_store(result[i, l], wp.tile_sum(wp.tile(a4 * scale)), offset=4)
    wp.tile_store(result[i, l], wp.tile_sum(wp.tile(a5 * scale)), offset=5)
    wp.tile_store(result[i, l], wp.tile_sum(wp.tile(a6 * scale)), offset=6)
    wp.tile_store(result[i, l], wp.tile_sum(wp.tile(a7 * scale)), offset=7)
    wp.tile_store(result[i, l], wp.tile_sum(wp.tile(a8 * scale)), offset=8)
    wp.tile_store(result[i, l], wp.tile_sum(wp.tile(a9 * scale)), offset=9)


def project(theta, phi, m, n, factors, channels, device):
    """Return (surface, mode, channel); the final channel is sine-odd."""
    if device not in ("cuda", "warp-cpu"):
        raise ValueError(f"unknown Warp mapping device: {device}")
    wp.init()
    if device == "cuda" and not wp.is_cuda_available():
        raise RuntimeError("runtime.device=cuda requires an available NVIDIA CUDA device")
    target = wp.get_device("cpu" if device == "warp-cpu" else "cuda")
    if theta.shape != phi.shape or channels.shape != (len(theta), 10, theta.shape[1]):
        raise ValueError("inconsistent angular projection arrays")
    modes = np.column_stack((m, n, factors))
    arrays = [wp.array(np.ascontiguousarray(x, dtype=np.float64), dtype=wp.float64,
                       device=target) for x in (theta, phi, modes, channels)]
    out = wp.empty((len(theta), len(modes), 10), dtype=wp.float64, device=target)
    wp.launch_tiled(_project, dim=(len(theta), len(modes)), inputs=arrays,
                    outputs=[out], block_dim=128, device=target)
    return out.numpy().copy()
