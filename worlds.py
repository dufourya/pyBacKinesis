"""
Library of classes defining environments for agent-based simulations.
Each class must contain the following methods:
'update' defines how the world evolves at each time step.
'record' defines which paramters are recorded.
'get_ligand_concentration' communicates ligand concentrations with the CellBody class.
'initialize_cell_positions' defines how cells are seeded into the world.
'check_world_boundaries' determines the physical interactions between cells and ophysical obstacles or boundaries.
"""

"""External libaries"""
import math
import numpy as np
from scipy import ndimage

try:
    from numba import njit, prange
    _HAS_NUMBA = True
except ImportError:
    _HAS_NUMBA = False

rng = np.random.default_rng()


def set_seed(seed):
    """Reset the module RNG with a deterministic seed."""
    global rng
    rng = np.random.default_rng(seed)


def _make_gaussian_kernel1d(sigma, truncate=4.0):
    radius = int(truncate * sigma + 0.5)
    if radius <= 0:
        return np.ones(1, dtype=np.float64), 0
    x = np.arange(-radius, radius + 1, dtype=np.float64)
    kernel = np.exp(-0.5 * (x / sigma) ** 2)
    kernel /= kernel.sum()
    return np.ascontiguousarray(kernel, dtype=np.float64), radius


if _HAS_NUMBA:
    @njit(cache=True)
    def _check_world_boundaries_kernel(pos, dims, collision, flow_dx):
        n_cells = pos.shape[0]
        d0 = dims[0]
        d1 = dims[1]
        d2 = dims[2]
        if flow_dx != 0.0:
            for i in range(n_cells):
                pos[i, 0] += flow_dx
        for i in range(n_cells):
            col = False
            x = pos[i, 0]
            if x > d0:
                pos[i, 0] = 2.0 * d0 - x
                col = True
            elif x < 0.0:
                pos[i, 0] = -x
                col = True
            y = pos[i, 1]
            if y > d1:
                pos[i, 1] = 2.0 * d1 - y
                col = True
            elif y < 0.0:
                pos[i, 1] = -y
                col = True
            z = pos[i, 2]
            if z > d2:
                pos[i, 2] = 2.0 * d2 - z
                col = True
            elif z < 0.0:
                pos[i, 2] = -z
                col = True
            collision[i] = col

    @njit(cache=True)
    def _exp_ligand_kernel(pos, bg, scaled_dir, scaled_offset, out):
        n_cells = pos.shape[0]
        n_lig = bg.shape[0]
        for i in range(n_cells):
            x = pos[i, 0]
            for l in range(n_lig):
                out[i, l] = bg[l] * math.exp(x * scaled_dir[l] + scaled_offset[l])

    @njit(cache=True)
    def _hill_ligand_kernel(pos, max_c, half_g, slope, g_dir, g_off, out):
        n_cells = pos.shape[0]
        n_lig = max_c.shape[0]
        for i in range(n_cells):
            x_eps = 0.01 + pos[i, 0]
            for l in range(n_lig):
                denom = x_eps * g_dir[l] + g_off[l]
                if denom < 1e-6:
                    denom = 1e-6
                out[i, l] = max_c[l] / (1.0 + (half_g[l] / denom) ** slope[l])

    @njit(cache=True)
    def _linear_ligand_kernel(pos, bg, slope, out):
        n_cells = pos.shape[0]
        n_lig = bg.shape[0]
        for i in range(n_cells):
            x = pos[i, 0]
            for l in range(n_lig):
                out[i, l] = bg[l] + x * slope[l]

    @njit(cache=True)
    def _scale_positions_kernel(pos, scaled, inv_scaling, max_x, max_y, max_z):
        n_cells = pos.shape[0]
        for i in range(n_cells):
            sx = int(pos[i, 0] * inv_scaling)
            if sx < 0:
                sx = 0
            elif sx > max_x:
                sx = max_x
            sy = int(pos[i, 1] * inv_scaling)
            if sy < 0:
                sy = 0
            elif sy > max_y:
                sy = max_y
            sz = int(pos[i, 2] * inv_scaling)
            if sz < 0:
                sz = 0
            elif sz > max_z:
                sz = max_z
            scaled[i, 0] = sx
            scaled[i, 1] = sy
            scaled[i, 2] = sz

    @njit(cache=True)
    def _resolve_obstacle_collisions_kernel(
        pos, scaled, obstacles, obstacles_indices, collision, world_scaling, inv_scaling, max_x, max_y, max_z
    ):
        n_cells = pos.shape[0]
        eps = 1e-6 * world_scaling
        for i in range(n_cells):
            sx = int(pos[i, 0] * inv_scaling)
            if sx < 0:
                sx = 0
            elif sx > max_x:
                sx = max_x
            sy = int(pos[i, 1] * inv_scaling)
            if sy < 0:
                sy = 0
            elif sy > max_y:
                sy = max_y
            sz = int(pos[i, 2] * inv_scaling)
            if sz < 0:
                sz = 0
            elif sz > max_z:
                sz = max_z

            if obstacles[sx, sy]:
                ox = obstacles_indices[0, sx, sy]
                oy = obstacles_indices[1, sx, sy]
                if ox < sx:
                    pos[i, 0] = (ox + 1.0) * world_scaling - eps
                elif ox > sx:
                    pos[i, 0] = ox * world_scaling + eps
                if oy < sy:
                    pos[i, 1] = (oy + 1.0) * world_scaling - eps
                elif oy > sy:
                    pos[i, 1] = oy * world_scaling + eps
                scaled[i, 0] = ox
                scaled[i, 1] = oy
                scaled[i, 2] = sz
                collision[i] = True
            else:
                scaled[i, 0] = sx
                scaled[i, 1] = sy
                scaled[i, 2] = sz

    @njit(cache=True)
    def _reflect_idx(idx, n):
        while idx < 0 or idx >= n:
            if idx < 0:
                idx = -idx - 1
            elif idx >= n:
                idx = 2 * n - 1 - idx
        return idx

    @njit(parallel=True, cache=True)
    def _consume_clip_bc_kernel(
        conc, k, buf, scaled, lig_consumed, inv_voxel_vol, source_val,
        obs_x, obs_y, obs_src_x, obs_src_y, has_obs
    ):
        nx, ny, nz = buf.shape
        for i in prange(nx):
            for j in range(ny):
                for z in range(nz):
                    buf[i, j, z] = conc[i, j, z, k]

        n_cells = scaled.shape[0]
        for c in range(n_cells):
            buf[scaled[c, 0], scaled[c, 1], scaled[c, 2]] -= lig_consumed[c, k] * inv_voxel_vol

        for i in prange(nx):
            for j in range(ny):
                for z in range(nz):
                    if buf[i, j, z] < 1e-12:
                        buf[i, j, z] = 1e-12

        if source_val > 0.0:
            last_x = nx - 1
            for j in prange(ny):
                for z in range(nz):
                    buf[last_x, j, z] = source_val

        if has_obs:
            n_obs = obs_x.shape[0]
            for idx in prange(n_obs):
                ox = obs_x[idx]
                oy = obs_y[idx]
                sx = obs_src_x[idx]
                sy = obs_src_y[idx]
                for z in range(nz):
                    buf[ox, oy, z] = buf[sx, sy, z]

    @njit(parallel=True, cache=True)
    def _gaussian_3d_numba(src, tmp, dst, conc, lig_idx, kernel, radius):
        nx, ny, nz = src.shape
        for i in prange(nx):
            for j in range(ny):
                for z in range(nz):
                    acc = 0.0
                    for d in range(-radius, radius + 1):
                        ii = _reflect_idx(i + d, nx)
                        acc += kernel[d + radius] * src[ii, j, z]
                    tmp[i, j, z] = acc
        for i in prange(nx):
            for j in range(ny):
                for z in range(nz):
                    acc = 0.0
                    for d in range(-radius, radius + 1):
                        jj = _reflect_idx(j + d, ny)
                        acc += kernel[d + radius] * tmp[i, jj, z]
                    dst[i, j, z] = acc
        for i in prange(nx):
            for j in range(ny):
                for z in range(nz):
                    acc = 0.0
                    for d in range(-radius, radius + 1):
                        zz = _reflect_idx(z + d, nz)
                        acc += kernel[d + radius] * dst[i, j, zz]
                    conc[i, j, z, lig_idx] = acc


class WorldRecords:
    """Stores chemical concentrations over time.

    For static 1D worlds (mode='static_x') and spatially uniform worlds
    (mode='uniform_t'), stores only the non-redundant dimensions and exposes
    `LigandConcentration` as a zero-copy broadcast view to avoid multi-GB
    allocations and pickle files.
    """

    def __init__(self, World, SampleNumber, SampleInterval, mode='full'):
        self.SampleInterval = SampleInterval
        self.Time = np.zeros(SampleNumber)
        self.Iterator = 0
        self._mode = mode
        self._X = int(World.DimensionsScaled[0])
        self._Y = int(World.DimensionsScaled[1])
        self._L = int(World.LigandNumber)
        if mode == 'full':
            self.LigandConcentration = np.zeros(
                (self._X, self._Y, self._L, SampleNumber), dtype=np.float32
            )
        elif mode == 'static_x':
            self._LigandProfile = np.zeros((self._X, self._L), dtype=np.float64)
            self._profile_recorded = False
        elif mode == 'uniform_t':
            self._LigandTimeSeries = np.zeros((1, 1, self._L, SampleNumber), dtype=np.float64)
        else:
            raise ValueError(f"Unknown WorldRecords mode: {mode}")

    @property
    def LigandConcentration(self):
        mode = getattr(self, '_mode', 'full')
        if mode == 'static_x':
            return np.broadcast_to(
                self._LigandProfile[:, None, :, None],
                (self._X, self._Y, self._L, len(self.Time)),
            )
        if mode == 'uniform_t':
            return np.broadcast_to(
                self._LigandTimeSeries,
                (self._X, self._Y, self._L, len(self.Time)),
            )
        if '_full_ligand_concentration' in self.__dict__:
            return self._full_ligand_concentration
        return self.__dict__['LigandConcentration']

    @LigandConcentration.setter
    def LigandConcentration(self, value):
        self._full_ligand_concentration = value

    def reset(self, SampleNumber):
        self.Time = np.zeros(SampleNumber)
        self.Iterator = 0
        if self._mode == 'full':
            shape = self._full_ligand_concentration.shape[:-1] + (SampleNumber,)
            self._full_ligand_concentration = np.zeros(shape, dtype=self._full_ligand_concentration.dtype)
        elif self._mode == 'uniform_t':
            self._LigandTimeSeries = np.zeros((1, 1, self._L, SampleNumber), dtype=np.float64)


class _BaseWorld:
    """Shared dimension handling, overrides, seeding, buffer management, and boundary reflection."""

    def _set_dimensions(self, dimensions, world_scaling):
        self.Dimensions = np.asarray(dimensions, dtype=np.int64)
        self._dims_float = np.ascontiguousarray(self.Dimensions, dtype=np.float64)
        self.WorldScaling = world_scaling
        self._inv_scaling = 1.0 / float(world_scaling)
        self.DimensionsScaled = np.uint16(self.Dimensions / self.WorldScaling)
        self._conc_buf = None

    def _apply_override(self, Override, SampleNumber=None, SampleInterval=None, mode=None):
        if Override is not None:
            print('Overriding parameters in World!')
            self.override_parameters(Override)
            self._set_dimensions(self.Dimensions, self.WorldScaling)
            self._refresh_derived_parameters()
            if SampleNumber is not None and SampleInterval is not None and mode is not None:
                self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode=mode)

    def _refresh_derived_parameters(self):
        pass

    def override_parameters(self, Override):
        for item in vars(Override):
            assert hasattr(self, item)
            val = getattr(Override, item)
            existing = getattr(self, item)
            if isinstance(existing, np.ndarray) and not isinstance(val, np.ndarray):
                val = np.asarray(val, dtype=existing.dtype)
            setattr(self, item, val)

    def _get_conc_buf(self, n_cells):
        buf = self._conc_buf
        if buf is None or buf.shape[0] != n_cells:
            buf = np.empty((n_cells, self.LigandNumber), dtype=np.float64)
            self._conc_buf = buf
        return buf

    def check_world_boundaries(self, CellBody):
        if _HAS_NUMBA:
            _check_world_boundaries_kernel(CellBody.Position, self._dims_float, CellBody.Collision, 0.0)
            return
        pos = CellBody.Position
        dims = self._dims_float
        over = pos > dims
        under = pos < 0.0
        has_over = bool(over.any())
        has_under = bool(under.any())
        if has_over or has_under:
            CellBody.Collision = np.any(over | under, axis=1)
            if has_over:
                dims_full = np.broadcast_to(dims, pos.shape)
                pos[over] = 2.0 * dims_full[over] - pos[over]
            if has_under:
                pos[under] = -pos[under]
        else:
            CellBody.Collision.fill(False)

    def initialize_cell_positions(self, CellBody):
        CellBody.Position = CellBody.Position * self._dims_float * rng.random((CellBody.CellNumber, 3))


class _MazeMixin:
    """Shared obstacle generation and obstacle collision resolution for maze worlds."""

    def _init_obstacles(self, shape_type='u', u_thickness=3, u_number_scaled=True):
        self.Obstacles = np.zeros(self.DimensionsScaled[:-1], dtype=bool)
        self.ObstaclesIndices = np.zeros(
            ((np.ndim(self.Obstacles),) + self.Obstacles.shape), dtype=np.int32
        )
        self.ObstaclesDensity = 0.2
        self.ObstaclesSize = 100
        self._u_thickness = u_thickness
        self._u_number_scaled = u_number_scaled
        if shape_type == 'u':
            self.initialize_u_shape_positions()
        elif shape_type == 'circle':
            self.initialize_circle_positions()
        elif shape_type == 'square':
            self.initialize_square_positions()
        elif shape_type == 'cross':
            self.initialize_cross_shape_positions()
        self._cache_obstacle_indices()

    def _cache_obstacle_indices(self):
        self._obs_x, self._obs_y = np.nonzero(self.Obstacles)
        self._obs_src_x = np.ascontiguousarray(self.ObstaclesIndices[0, self._obs_x, self._obs_y], dtype=np.int32)
        self._obs_src_y = np.ascontiguousarray(self.ObstaclesIndices[1, self._obs_x, self._obs_y], dtype=np.int32)
        self._obs_x = np.ascontiguousarray(self._obs_x, dtype=np.int32)
        self._obs_y = np.ascontiguousarray(self._obs_y, dtype=np.int32)

    def _resolve_obstacle_collisions(self, CellBody):
        if _HAS_NUMBA:
            if not hasattr(CellBody, 'PositionScaledWorld') or CellBody.PositionScaledWorld.shape[0] != CellBody.CellNumber:
                CellBody.PositionScaledWorld = np.empty((CellBody.CellNumber, 3), dtype=np.uint16)
            _resolve_obstacle_collisions_kernel(
                CellBody.Position,
                CellBody.PositionScaledWorld,
                self.Obstacles,
                self.ObstaclesIndices,
                CellBody.Collision,
                float(self.WorldScaling),
                self._inv_scaling,
                int(self.DimensionsScaled[0]) - 1,
                int(self.DimensionsScaled[1]) - 1,
                int(self.DimensionsScaled[2]) - 1,
            )
            return

        scaled = np.uint16(CellBody.Position / self.WorldScaling)
        np.minimum(scaled, self.DimensionsScaled - 1, out=scaled)
        CellBody.PositionScaledWorld = scaled
        collisions = self.Obstacles[scaled[:, 0], scaled[:, 1]]
        if collisions.any():
            col_scaled = scaled[collisions, :2]
            obs_idx = self.ObstaclesIndices[:, col_scaled[:, 0], col_scaled[:, 1]].T
            eps = 1e-6 * self.WorldScaling
            pos_col = CellBody.Position[collisions, :2]
            lt_x = obs_idx[:, 0] < col_scaled[:, 0]
            gt_x = obs_idx[:, 0] > col_scaled[:, 0]
            pos_col[lt_x, 0] = (obs_idx[lt_x, 0] + 1.0) * self.WorldScaling - eps
            pos_col[gt_x, 0] = obs_idx[gt_x, 0] * self.WorldScaling + eps
            lt_y = obs_idx[:, 1] < col_scaled[:, 1]
            gt_y = obs_idx[:, 1] > col_scaled[:, 1]
            pos_col[lt_y, 1] = (obs_idx[lt_y, 1] + 1.0) * self.WorldScaling - eps
            pos_col[gt_y, 1] = obs_idx[gt_y, 1] * self.WorldScaling + eps
            CellBody.Position[collisions, :2] = pos_col
            scaled[collisions, :2] = obs_idx
            CellBody.Collision = np.logical_or(CellBody.Collision, collisions)

    def initialize_circle_positions(self):
        number = np.uint16(
            self.ObstaclesDensity * self.DimensionsScaled[0] * self.DimensionsScaled[1]
            / (np.pi * (self.ObstaclesSize / 2 / self.WorldScaling) ** 2)
        )
        self.Obstacles[
            np.unravel_index(rng.integers(self.Obstacles.size, size=number), self.Obstacles.shape)
        ] = True
        distances = ndimage.distance_transform_edt(~self.Obstacles)
        self.Obstacles = distances < self.ObstaclesSize / self.WorldScaling / 2
        ndimage.distance_transform_edt(self.Obstacles, return_indices=True, indices=self.ObstaclesIndices)
        self._cache_obstacle_indices()

    def initialize_square_positions(self):
        shape = np.ones(np.uint16(np.ones(2) * self.ObstaclesSize / self.WorldScaling))
        number = np.uint16(
            self.ObstaclesDensity * self.DimensionsScaled[0] * self.DimensionsScaled[1] / np.sum(shape)
        )
        self.Obstacles[
            np.unravel_index(rng.integers(self.Obstacles.size, size=number), self.Obstacles.shape)
        ] = True
        self.Obstacles = ndimage.binary_dilation(self.Obstacles, shape)
        self.Obstacles = ndimage.binary_fill_holes(self.Obstacles).astype(bool)
        ndimage.distance_transform_edt(self.Obstacles, return_indices=True, indices=self.ObstaclesIndices)
        self._cache_obstacle_indices()

    def initialize_u_shape_positions(self):
        t = getattr(self, '_u_thickness', 3)
        shape = np.zeros(np.uint16(np.ones(2) * self.ObstaclesSize / self.WorldScaling), dtype=bool)
        shape[:, :t] = True
        shape[-t:, :] = True
        shape[:, -t:] = True
        if getattr(self, '_u_number_scaled', True):
            number = np.uint16(
                self.ObstaclesDensity * self.DimensionsScaled[0] * self.DimensionsScaled[1] / np.sum(shape)
            )
        else:
            number = np.uint16(
                self.ObstaclesDensity * self.Dimensions[0] * self.Dimensions[1] / self.ObstaclesSize ** 2
            )
        self.Obstacles[
            np.unravel_index(rng.integers(self.Obstacles.size, size=number), self.Obstacles.shape)
        ] = True
        self.Obstacles = ndimage.binary_dilation(self.Obstacles, shape)
        self.Obstacles = ndimage.binary_fill_holes(self.Obstacles)
        ndimage.distance_transform_edt(self.Obstacles, return_indices=True, indices=self.ObstaclesIndices)
        self._cache_obstacle_indices()

    def initialize_cross_shape_positions(self):
        shape = np.zeros(np.uint16(np.ones(2) * self.ObstaclesSize / self.WorldScaling), dtype=bool)
        lo = np.uint16(shape.shape[1] / 2 - 1.5)
        hi = np.uint16(shape.shape[1] / 2 + 1.5)
        shape[:, lo:hi] = True
        shape[lo:hi, :] = True
        number = np.uint16(
            self.ObstaclesDensity * self.DimensionsScaled[0] * self.DimensionsScaled[1] / np.sum(shape)
        )
        self.Obstacles[
            np.unravel_index(rng.integers(self.Obstacles.size, size=number), self.Obstacles.shape)
        ] = True
        self.Obstacles = ndimage.binary_dilation(self.Obstacles, shape)
        self.Obstacles = ndimage.binary_fill_holes(self.Obstacles)
        ndimage.distance_transform_edt(self.Obstacles, return_indices=True, indices=self.ObstaclesIndices)
        self._cache_obstacle_indices()


class BoxExponential(_BaseWorld):
    """Exponential gradients in a closed box"""

    def __init__(self, SampleNumber, SampleInterval, Override=None):
        self.LigandNumber = 2
        self.LigandGradientLengthScale = np.array([4e2, 4e2], dtype=np.float64)
        self.LigandBackgroundConcentration = np.array([1, 1], dtype=np.float64)
        self._set_dimensions([1e4, 1e3, 1e3], 1)
        self.GradientDirection = np.array([1, 1], dtype=np.float64)
        self.GradientOffset = np.array([0, self.Dimensions[0]], dtype=np.float64)
        self._refresh_derived_parameters()
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='static_x')
        self._apply_override(Override, SampleNumber, SampleInterval, mode='static_x')

    def _refresh_derived_parameters(self):
        self._inv_length_scale = 1.0 / self.LigandGradientLengthScale
        self._scaled_dir = np.ascontiguousarray(self.GradientDirection / self.LigandGradientLengthScale, dtype=np.float64)
        self._scaled_offset = np.ascontiguousarray(self.GradientOffset / self.LigandGradientLengthScale, dtype=np.float64)

    def update(self, CellBody, SimulationTimeStep):
        self.check_world_boundaries(CellBody)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        if not self.Records._profile_recorded:
            x = np.arange(self.DimensionsScaled[0], dtype=np.float64)[:, None] * self.WorldScaling
            self.Records._LigandProfile[:] = self.LigandBackgroundConcentration[None, :] * np.exp(
                x * self._scaled_dir[None, :] + self._scaled_offset[None, :]
            )
            self.Records._profile_recorded = True
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        if _HAS_NUMBA:
            out = self._get_conc_buf(CellBody.CellNumber)
            _exp_ligand_kernel(CellBody.Position, self.LigandBackgroundConcentration, self._scaled_dir, self._scaled_offset, out)
            return out
        x = CellBody.Position[:, 0, None]
        return self.LigandBackgroundConcentration[None, :] * np.exp(
            x * self._scaled_dir[None, :] + self._scaled_offset[None, :]
        )


class BoxHillEquation(_BaseWorld):
    """Sigmoidal gradients in a closed box"""

    def __init__(self, SampleNumber, SampleInterval, Override=None):
        self.LigandNumber = 2
        self.LigandMaxConcentration = np.array([1e4, 1e4], dtype=np.float64)
        self.LigandHalfGradient = np.array([5e3, 5e3], dtype=np.float64)
        self.LigandGradientSlope = np.array([3, 3], dtype=np.float64)
        self._set_dimensions([1e4, 1e3, 1e3], 1)
        self.GradientDirection = np.array([1, -1], dtype=np.float64)
        self.GradientOffset = np.array([0, self.Dimensions[0]], dtype=np.float64)
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='static_x')
        self._apply_override(Override, SampleNumber, SampleInterval, mode='static_x')

    def update(self, CellBody, SimulationTimeStep):
        self.check_world_boundaries(CellBody)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        if not self.Records._profile_recorded:
            x = (np.arange(self.DimensionsScaled[0], dtype=np.float64) + 0.5)[:, None] * self.WorldScaling
            denom = np.maximum(x * self.GradientDirection[None, :] + self.GradientOffset[None, :], 1e-6)
            self.Records._LigandProfile[:] = self.LigandMaxConcentration[None, :] / (
                1.0 + (self.LigandHalfGradient[None, :] / denom) ** self.LigandGradientSlope[None, :]
            )
            self.Records._profile_recorded = True
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        if _HAS_NUMBA:
            out = self._get_conc_buf(CellBody.CellNumber)
            _hill_ligand_kernel(
                CellBody.Position,
                self.LigandMaxConcentration,
                self.LigandHalfGradient,
                self.LigandGradientSlope,
                self.GradientDirection,
                self.GradientOffset,
                out,
            )
            return out
        denom = np.maximum(
            (0.01 + CellBody.Position[:, 0, None]) * self.GradientDirection[None, :] + self.GradientOffset[None, :],
            1e-6,
        )
        return self.LigandMaxConcentration[None, :] / (
            1.0 + (self.LigandHalfGradient[None, :] / denom) ** self.LigandGradientSlope[None, :]
        )


class BoxLinear(_BaseWorld):
    """Linear gradients in a closed box"""

    def __init__(self, SampleNumber, SampleInterval, Override=None):
        self.GradientSlope = np.array([0.1, -0.1], dtype=np.float64)
        self.LigandBackgroundConcentration = np.array([1, 1e3 + 1], dtype=np.float64)
        self.LigandNumber = 2
        self._set_dimensions([10000, 1000, 100], 100)
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='static_x')
        self._apply_override(Override, SampleNumber, SampleInterval, mode='static_x')

    def update(self, CellBody, SimulationTimeStep):
        self.check_world_boundaries(CellBody)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        if not self.Records._profile_recorded:
            x = np.arange(self.DimensionsScaled[0], dtype=np.float64)[:, None] * self.WorldScaling
            self.Records._LigandProfile[:] = (
                self.LigandBackgroundConcentration[None, :] + x * self.GradientSlope[None, :]
            )
            self.Records._profile_recorded = True
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        if _HAS_NUMBA:
            out = self._get_conc_buf(CellBody.CellNumber)
            _linear_ligand_kernel(CellBody.Position, self.LigandBackgroundConcentration, self.GradientSlope, out)
            return out
        return self.LigandBackgroundConcentration[None, :] + CellBody.Position[:, 0, None] * self.GradientSlope[None, :]


class ThreadmillLinear(_BaseWorld):
    """Linear gradients in a closed box with bulk flow"""

    def __init__(self, SampleNumber, SampleInterval, Override=None):
        self.GradientSlope = np.array([5e-3, 5e-3], dtype=np.float64)
        self.LigandBackgroundConcentration = np.array([1e-6, 1e-6], dtype=np.float64)
        self.LigandNumber = 2
        self._set_dimensions([50000, 5000, 5000], 10)
        self.FlowRate = -20.0
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='static_x')
        self._apply_override(Override, SampleNumber, SampleInterval, mode='static_x')

    def update(self, CellBody, SimulationTimeStep):
        if _HAS_NUMBA:
            _check_world_boundaries_kernel(
                CellBody.Position, self._dims_float, CellBody.Collision, float(self.FlowRate * SimulationTimeStep)
            )
        else:
            CellBody.Position[:, 0] += self.FlowRate * SimulationTimeStep
            self.check_world_boundaries(CellBody)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        if not self.Records._profile_recorded:
            x = np.arange(self.DimensionsScaled[0], dtype=np.float64)[:, None] * self.WorldScaling
            self.Records._LigandProfile[:] = (
                self.LigandBackgroundConcentration[None, :] + x * self.GradientSlope[None, :]
            )
            self.Records._profile_recorded = True
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        if _HAS_NUMBA:
            out = self._get_conc_buf(CellBody.CellNumber)
            _linear_ligand_kernel(CellBody.Position, self.LigandBackgroundConcentration, self.GradientSlope, out)
            return out
        return self.LigandBackgroundConcentration[None, :] + CellBody.Position[:, 0, None] * self.GradientSlope[None, :]

    def initialize_cell_positions(self, CellBody):
        CellBody.Position[:, 0] = CellBody.Position[:, 0] * self._dims_float[0] * 0.95
        CellBody.Position[:, 1:] = CellBody.Position[:, 1:] * self._dims_float[1:] * rng.random((CellBody.CellNumber, 2))


class ThreadmillExponential(_BaseWorld):
    """Exponential gradients in a closed box with bulk flow"""

    def __init__(self, SampleNumber, SampleInterval, Override=None):
        self.LigandNumber = 2
        self.LigandGradientLengthScale = np.array([1e3, 1e3], dtype=np.float64)
        self.LigandBackgroundConcentration = np.array([1, 1], dtype=np.float64)
        self._set_dimensions([1.5e4, 1.5e3, 1.5e3], 10)
        self.FlowRate = -1.0
        self._refresh_derived_parameters()
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='static_x')
        self._apply_override(Override, SampleNumber, SampleInterval, mode='static_x')

    def _refresh_derived_parameters(self):
        self._inv_length_scale = np.ascontiguousarray(1.0 / self.LigandGradientLengthScale, dtype=np.float64)
        self._zero_offset = np.zeros(self.LigandNumber, dtype=np.float64)

    def update(self, CellBody, SimulationTimeStep):
        if _HAS_NUMBA:
            _check_world_boundaries_kernel(
                CellBody.Position, self._dims_float, CellBody.Collision, float(self.FlowRate * SimulationTimeStep)
            )
        else:
            CellBody.Position[:, 0] += self.FlowRate * SimulationTimeStep
            self.check_world_boundaries(CellBody)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        if not self.Records._profile_recorded:
            x = np.arange(self.DimensionsScaled[0], dtype=np.float64)[:, None] * self.WorldScaling
            self.Records._LigandProfile[:] = self.LigandBackgroundConcentration[None, :] * np.exp(
                x * self._inv_length_scale[None, :]
            )
            self.Records._profile_recorded = True
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        if _HAS_NUMBA:
            out = self._get_conc_buf(CellBody.CellNumber)
            _exp_ligand_kernel(CellBody.Position, self.LigandBackgroundConcentration, self._inv_length_scale, self._zero_offset, out)
            return out
        return self.LigandBackgroundConcentration[None, :] * np.exp(
            CellBody.Position[:, 0, None] * self._inv_length_scale[None, :]
        )

    def initialize_cell_positions(self, CellBody):
        CellBody.Position[:, 0] = CellBody.Position[:, 0] * self._dims_float[0] * 0.5
        CellBody.Position[:, 1:] = CellBody.Position[:, 1:] * self._dims_float[1:] * rng.random((CellBody.CellNumber, 2))


class StepLigand(_BaseWorld):
    """Uniform chemical concentrations with sudden changes at specified times"""

    def __init__(self, SampleNumber, SampleInterval, Override=None):
        self.LigandNumber = 2
        self._set_dimensions([5000, 5000, 50], 100)
        self._step_concentrations = (
            np.array([1.0, 1.0]),
            np.array([6.0, 1.0]),
            np.array([6.0, 4.0]),
            np.array([1.0, 4.0]),
        )
        self.LigandConcentration = self._step_concentrations[0]
        self.Time = 0.0
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='uniform_t')
        self._apply_override(Override, SampleNumber, SampleInterval, mode='uniform_t')

    def update(self, CellBody, SimulationTimeStep):
        self.Time += SimulationTimeStep
        if self.Time > 70:
            self.LigandConcentration = self._step_concentrations[0]
        elif self.Time > 50:
            self.LigandConcentration = self._step_concentrations[3]
        elif self.Time > 30:
            self.LigandConcentration = self._step_concentrations[2]
        elif self.Time > 10:
            self.LigandConcentration = self._step_concentrations[1]
        self.check_world_boundaries(CellBody)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        self.Records._LigandTimeSeries[0, 0, :, self.Records.Iterator] = self.LigandConcentration
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        out = self._get_conc_buf(CellBody.CellNumber)
        out[:] = self.LigandConcentration
        return out


class _ReactionDiffusionMixin:
    """Shared Gaussian kernel caching and Numba/SciPy 3D reaction-diffusion updates."""

    def _init_diffusion_buffers(self):
        self.LigandConcentration = (
            np.ones(np.append(self.DimensionsScaled, self.LigandNumber), dtype=np.float64)
            * self.LigandInitialConcentration[None, None, None, :]
        )
        self._inv_voxel_volume = 1.0 / (self.WorldScaling ** 3)
        shape_3d = tuple(int(v) for v in self.DimensionsScaled)
        self._diff_buf = np.empty(shape_3d, dtype=np.float64)
        self._diff_tmp = np.empty(shape_3d, dtype=np.float64)
        self._diff_dst = np.empty(shape_3d, dtype=np.float64)
        self._cached_dt = None
        self._cached_sigmas = None
        self._cached_kernels = None

    def _ensure_diffusion_kernels(self, SimulationTimeStep):
        if self._cached_dt != SimulationTimeStep:
            self._cached_dt = SimulationTimeStep
            self._cached_sigmas = np.sqrt(
                self.LigandDiffusionCoefficient / self.WorldScaling * SimulationTimeStep
            )
            self._cached_kernels = [
                _make_gaussian_kernel1d(float(s)) for s in self._cached_sigmas
            ]


class Maze_and_Diffusion(_ReactionDiffusionMixin, _MazeMixin, _BaseWorld):
    """Reaction-diffusion gradients with physical obstacles"""

    def __init__(self, SampleNumber, SampleInterval, Override=None):
        self._set_dimensions([5000, 500, 100], 10)
        self.LigandNumber = 2
        self.LigandSourceConcentration = np.array([1000, 0], dtype=np.float64)
        self.LigandInitialConcentration = np.array([1000, 1e-6], dtype=np.float64)
        self.LigandDiffusionCoefficient = np.array([5e2, 4e2], dtype=np.float64)
        self._init_obstacles(shape_type='u', u_thickness=3, u_number_scaled=True)
        self._init_diffusion_buffers()
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='full')
        if Override is not None:
            self._apply_override(Override, SampleNumber, SampleInterval, mode='full')
            self._init_obstacles(shape_type='u', u_thickness=3, u_number_scaled=True)
            self._init_diffusion_buffers()

    def update(self, CellBody, SimulationTimeStep):
        self.check_world_boundaries(CellBody)
        self.update_consumption_diffusion(CellBody, SimulationTimeStep)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        self.Records.LigandConcentration[:, :, :, self.Records.Iterator] = np.mean(
            self.LigandConcentration, axis=2
        )
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        scaled = CellBody.PositionScaledWorld
        return self.LigandConcentration[scaled[:, 0], scaled[:, 1], scaled[:, 2], :]

    def check_world_boundaries(self, CellBody):
        super().check_world_boundaries(CellBody)
        self._resolve_obstacle_collisions(CellBody)

    def initialize_cell_positions(self, CellBody):
        super().initialize_cell_positions(CellBody)
        CellBody.PositionScaledWorld = np.uint16(CellBody.Position / self.WorldScaling)
        np.minimum(CellBody.PositionScaledWorld, self.DimensionsScaled - 1, out=CellBody.PositionScaledWorld)

    def update_consumption_diffusion(self, CellBody, SimulationTimeStep):
        self._ensure_diffusion_kernels(SimulationTimeStep)
        scaled = CellBody.PositionScaledWorld
        has_obs = self._obs_x.size > 0
        if _HAS_NUMBA:
            for k in range(self.LigandNumber):
                kernel, radius = self._cached_kernels[k]
                _consume_clip_bc_kernel(
                    self.LigandConcentration,
                    k,
                    self._diff_buf,
                    scaled,
                    CellBody.LigandConsumed,
                    self._inv_voxel_volume,
                    float(self.LigandSourceConcentration[k]),
                    self._obs_x,
                    self._obs_y,
                    self._obs_src_x,
                    self._obs_src_y,
                    has_obs,
                )
                if radius > 0:
                    _gaussian_3d_numba(
                        self._diff_buf, self._diff_tmp, self._diff_dst,
                        self.LigandConcentration, k, kernel, radius
                    )
                else:
                    self.LigandConcentration[:, :, :, k] = self._diff_buf
            return

        idx = (scaled[:, 0], scaled[:, 1], scaled[:, 2])
        for k in range(self.LigandNumber):
            conc_k = self.LigandConcentration[:, :, :, k]
            np.subtract.at(conc_k, idx, CellBody.LigandConsumed[:, k] * self._inv_voxel_volume)
            np.clip(conc_k, 1e-12, None, out=conc_k)
            if self.LigandSourceConcentration[k] > 0:
                conc_k[-1, :, :] = self.LigandSourceConcentration[k]
            if has_obs:
                conc_k[self._obs_x, self._obs_y, :] = conc_k[self._obs_src_x, self._obs_src_y, :]
            np.copyto(self._diff_buf, conc_k)
            ndimage.gaussian_filter(self._diff_buf, sigma=self._cached_sigmas[k], output=self._diff_buf)
            conc_k[:] = self._diff_buf


class OpenCapillary(_ReactionDiffusionMixin, _BaseWorld):
    """Reaction-diffusion gradients with a constant source"""

    def __init__(self, SampleNumber, SampleInterval, Override=None):
        self._set_dimensions([10000, 1000, 100], 25)
        self.LigandNumber = 2
        self.LigandSourceConcentration = np.array([1e3, 1e3], dtype=np.float64)
        self.LigandInitialConcentration = np.array([1e3, 1e3], dtype=np.float64)
        self.LigandDiffusionCoefficient = np.array([1e3, 1e3], dtype=np.float64)
        self._empty_obs = np.empty(0, dtype=np.int32)
        self._init_diffusion_buffers()
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='full')
        if Override is not None:
            self._apply_override(Override, SampleNumber, SampleInterval, mode='full')
            self._init_diffusion_buffers()

    def update(self, CellBody, SimulationTimeStep):
        self.check_world_boundaries(CellBody)
        self.update_consumption_diffusion(CellBody, SimulationTimeStep)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        self.Records.LigandConcentration[:, :, :, self.Records.Iterator] = np.mean(
            self.LigandConcentration, axis=2
        )
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        scaled = CellBody.PositionScaledWorld
        return self.LigandConcentration[scaled[:, 0], scaled[:, 1], scaled[:, 2], :]

    def check_world_boundaries(self, CellBody):
        super().check_world_boundaries(CellBody)
        if _HAS_NUMBA:
            if not hasattr(CellBody, 'PositionScaledWorld') or CellBody.PositionScaledWorld.shape[0] != CellBody.CellNumber:
                CellBody.PositionScaledWorld = np.empty((CellBody.CellNumber, 3), dtype=np.uint16)
            _scale_positions_kernel(
                CellBody.Position,
                CellBody.PositionScaledWorld,
                self._inv_scaling,
                int(self.DimensionsScaled[0]) - 1,
                int(self.DimensionsScaled[1]) - 1,
                int(self.DimensionsScaled[2]) - 1,
            )
        else:
            scaled = np.uint16(CellBody.Position / self.WorldScaling)
            np.minimum(scaled, self.DimensionsScaled - 1, out=scaled)
            CellBody.PositionScaledWorld = scaled

    def initialize_cell_positions(self, CellBody):
        super().initialize_cell_positions(CellBody)
        CellBody.PositionScaledWorld = np.uint16(CellBody.Position / self.WorldScaling)
        np.minimum(CellBody.PositionScaledWorld, self.DimensionsScaled - 1, out=CellBody.PositionScaledWorld)

    def update_consumption_diffusion(self, CellBody, SimulationTimeStep):
        self._ensure_diffusion_kernels(SimulationTimeStep)
        scaled = CellBody.PositionScaledWorld
        if _HAS_NUMBA:
            for k in range(self.LigandNumber):
                kernel, radius = self._cached_kernels[k]
                _consume_clip_bc_kernel(
                    self.LigandConcentration,
                    k,
                    self._diff_buf,
                    scaled,
                    CellBody.LigandConsumed,
                    self._inv_voxel_volume,
                    float(self.LigandSourceConcentration[k]),
                    self._empty_obs,
                    self._empty_obs,
                    self._empty_obs,
                    self._empty_obs,
                    False,
                )
                if radius > 0:
                    _gaussian_3d_numba(
                        self._diff_buf, self._diff_tmp, self._diff_dst,
                        self.LigandConcentration, k, kernel, radius
                    )
                else:
                    self.LigandConcentration[:, :, :, k] = self._diff_buf
            return

        idx = (scaled[:, 0], scaled[:, 1], scaled[:, 2])
        for k in range(self.LigandNumber):
            conc_k = self.LigandConcentration[:, :, :, k]
            np.subtract.at(conc_k, idx, CellBody.LigandConsumed[:, k] * self._inv_voxel_volume)
            np.clip(conc_k, 1e-12, None, out=conc_k)
            if self.LigandSourceConcentration[k] > 0:
                conc_k[-1, :, :] = self.LigandSourceConcentration[k]
            np.copyto(self._diff_buf, conc_k)
            ndimage.gaussian_filter(self._diff_buf, sigma=self._cached_sigmas[k], output=self._diff_buf)
            conc_k[:] = self._diff_buf


class Maze_and_Exponential(_MazeMixin, _BaseWorld):
    """Exponential gradients with physical obstacles"""

    def __init__(self, SampleNumber, SampleInterval, Override=None):
        self._set_dimensions([1000, 1000, 100], 25)
        self.LigandNumber = 2
        self.LigandBackgroundConcentration = np.array([1e2, 1e2], dtype=np.float64)
        self.LigandGradientLengthScale = np.array([3e3, 3e3], dtype=np.float64)
        self._refresh_derived_parameters()
        self._init_obstacles(shape_type='u', u_thickness=5, u_number_scaled=False)
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='static_x')
        if Override is not None:
            self._apply_override(Override, SampleNumber, SampleInterval, mode='static_x')
            self._init_obstacles(shape_type='u', u_thickness=5, u_number_scaled=False)

    def _refresh_derived_parameters(self):
        self._inv_length_scale = np.ascontiguousarray(1.0 / self.LigandGradientLengthScale, dtype=np.float64)
        self._zero_offset = np.zeros(self.LigandNumber, dtype=np.float64)

    def update(self, CellBody, SimulationTimeStep):
        self.check_world_boundaries(CellBody)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        if not self.Records._profile_recorded:
            x = np.arange(self.DimensionsScaled[0], dtype=np.float64)[:, None] * self.WorldScaling
            self.Records._LigandProfile[:] = self.LigandBackgroundConcentration[None, :] * np.exp(
                x * self._inv_length_scale[None, :]
            )
            self.Records._profile_recorded = True
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        if _HAS_NUMBA:
            out = self._get_conc_buf(CellBody.CellNumber)
            _exp_ligand_kernel(CellBody.Position, self.LigandBackgroundConcentration, self._inv_length_scale, self._zero_offset, out)
            return out
        return self.LigandBackgroundConcentration[None, :] * np.exp(
            CellBody.Position[:, 0, None] * self._inv_length_scale[None, :]
        )

    def initialize_cell_positions(self, CellBody):
        super().initialize_cell_positions(CellBody)
        CellBody.PositionScaledWorld = np.uint16(CellBody.Position / self.WorldScaling)
        np.minimum(CellBody.PositionScaledWorld, self.DimensionsScaled - 1, out=CellBody.PositionScaledWorld)

    def check_world_boundaries(self, CellBody):
        super().check_world_boundaries(CellBody)
        self._resolve_obstacle_collisions(CellBody)
