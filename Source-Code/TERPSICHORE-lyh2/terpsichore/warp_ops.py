"""Resident Warp FP64 block-sparse products for shift-invert iterations."""
import numpy as np
import warp as wp


@wp.kernel(enable_backward=False)
def _spmv(ptr: wp.array(dtype=wp.int32), col: wp.array(dtype=wp.int32),
          blocks: wp.array3d(dtype=wp.float64), x: wp.array(dtype=wp.float64),
          y: wp.array(dtype=wp.float64)):
    row, j, lane = wp.tid()
    m = blocks.shape[1]
    total = wp.float64(0.)
    for b in range(ptr[row], ptr[row+1]):
        base = col[b]*m
        for k in range(lane, m, wp.block_dim()):
            total += blocks[b,j,k]*x[base+k]
    wp.tile_store(y, wp.tile_sum(wp.tile(total)), offset=row*m+j)


class WarpForm:
    """Only transfer Krylov vectors per application. No vacuum zero blocks."""
    def __init__(self, form, device):
        wp.init()
        if device not in ("cuda", "warp-cpu"):
            raise ValueError("unknown Warp target")
        if device == "cuda" and not wp.is_cuda_available():
            raise RuntimeError("no CUDA device available")
        self.target = wp.get_device("cpu" if device == "warp-cpu" else "cuda")
        # Skip empty blocks before packing: the mass matrix has no
        # vacuum inertia and reduced models have no X-Y mass coupling.
        a = form.as_bsr(compact=True)
        self.arrays = [wp.array(x,dtype=d,device=self.target) for x,d in
                       ((a.indptr,wp.int32),(a.indices,wp.int32),(a.data,wp.float64))]
        self.shape = (2*form.N+1,form.M)
        self.x, self.y = (wp.empty(form.size,dtype=wp.float64,device=self.target)
                          for _ in range(2))

    def __call__(self, x):
        self.x.assign(np.ascontiguousarray(x,dtype=np.float64))
        wp.launch_tiled(_spmv,dim=self.shape,inputs=[*self.arrays,self.x],
                        outputs=[self.y],block_dim=64,device=self.target)
        return self.y.numpy().copy()
